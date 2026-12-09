"""Bound the effect of two poorly integrated charts at any allowed peak efficiency."""

import argparse
import csv
import gzip
import hashlib
from pathlib import Path

import numpy as np
from scipy.stats import poisson, t

from inputs import DIRECT_EW, HERE, fourlepton_files, read_json, write_result
from scan import ALPHA
from sideband_power import OnOff
from sideband_scan import SidebandScan


CHARTS = {"4e": "G1985", "4mu": "G1001.007"}


class BoundedLeptonRate(OnOff):
    """Calibrate at the largest null rate and evaluate power at the smallest alternative rate."""

    def __init__(self, scenario, lower, upper):
        super().__init__("combined", scenario)
        self.lower = lower
        self.b4 = upper

    def lepton_laws(self, lumi, alpha):
        null, _, score, size = super().lepton_laws(lumi, alpha)
        alternative = poisson.pmf(np.arange(len(null)), lumi*(self.lower + self.s4))
        return null, alternative, score, size


def source_audit(model, pack, folder):
    audit = {}
    for flavour, label in CHARTS.items():
        sample = "ew4ljj_" + flavour
        row = next(r for r in pack["prompt_samples"] if r["generation"]["name"] == sample)
        chart = "P1_qq_llllqq/" + label
        roster = folder / sample / "chart-normalizations.csv"
        candidates = folder / sample / "fit-sources.csv.gz"
        for file,digest in ((roster, row["pilot_normalization_support"]["chart_normalizations_sha256"]),
                            (candidates, row["source_audit"]["fit_sources_sha256"])):
            if hashlib.sha256(file.read_bytes()).hexdigest() != digest:
                raise ValueError(f"Native source file differs from the archived projection: {file.name}")
        with roster.open() as fp:
            normalization = next(r for r in csv.DictReader(fp) if r["chart"] == chart)
        nums = np.zeros((len(pack["flavours"]), len(pack["mass_edges_gev"])-1))
        negative_sources, outlier_peak = set(), set()
        response_by_source = {}
        negative_sum = peak_fb = 0.
        with gzip.open(candidates, "rt") as fp:
            for source in csv.DictReader(fp):
                channel = int(source["channel"])
                c = model.comp[channel]
                if c["name"] != pack["flavours"][channel-1]:
                    raise ValueError("Native source and fit flavour maps differ")
                mass = float(source["mass_gev"])
                cell = np.searchsorted(c["edges"], mass, side="right") - 1
                response = float(source["response_probability"])
                if not 0 <= cell < nums.shape[1] or not 0 <= response <= 1:
                    raise ValueError("Candidate is outside the declared mass or response range")
                src_id = int(source["source"])
                response_by_source[src_id] = response_by_source.get(src_id, 0.) + response
                weight = 1000*float(source["weight_pb"])*response
                nums[channel-1, cell] += weight
                if weight < 0:
                    negative_sum += weight
                    negative_sources.add(src_id)
                if source["chart"] == chart and c["mask"][model.anchor, cell]:
                    outlier_peak.add(src_id)
                    peak_fb += weight
        archived = np.zeros_like(nums)
        for cell, rate in row["rates_fb"]:
            archived.flat[cell] += rate
        np.testing.assert_allclose(nums, archived, rtol=1e-9, atol=1e-15)
        if max(response_by_source.values(), default=0.) > 1. + 1e-10:
            raise ValueError("Detector replicas exceed unit response per hard source")
        audit[flavour] = dict(chart=chart, native_chart_fb=1000*float(normalization["native_cross_section_pb"]),
                              chart_sources=int(normalization["native_events"]), peak_sources=len(outlier_peak),
                              peak_fb=peak_fb, accepted_negative_sources_100_170=len(negative_sources),
                              accepted_negative_sum_100_170_fb=negative_sum)
    return audit


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fit", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    model = SidebandScan("combined", DIRECT_EW)
    fit = read_json(a.fit)
    if fit["scan_input_sha256"] != model.fingerprint():
        raise ValueError("The chart bound requires the same central native fit")
    path = fourlepton_files(DIRECT_EW)[1]
    audit = source_audit(model, read_json(path), path.parent)
    probe = read_json(path.parent / "error-probe.json")
    signs = read_json(path.parent / "error-probe-positive-weights.json")
    positive_ratio = {}
    upper = {}
    for flavour, record in audit.items():
        info = probe["summary"][flavour]
        rate = info["xsec_fb"]
        base = probe["baseline"]["native/" + flavour + "/" + CHARTS[flavour]]
        np.testing.assert_allclose(base["xsec_fb"], record["native_chart_fb"], rtol=1e-7, atol=1e-15)
        # The four independent seed integrals motivate a stress endpoint.
        # No finite-sample coverage claim is made for these integration errors.
        se = max(rate["between_seed_se"], info["native_quadrature_se_fb"])
        upper[flavour] = max(0., rate["equal_mean"] + t.ppf(.95,3)*se)
        reps = [r for r in signs["replicas"].values() if r["flavour"] == flavour]
        if len(reps) != 4 or any(r["negative_events"] for r in reps):
            raise ValueError("The targeted hard records changed their sign convention")
        positive_ratio[flavour] = max(1., *(0.5*(1 + r["native_absolute_integration_fb"]/r["integral_fb"]) for r in reps))
    other = model.onoff.b4 - sum(r["peak_fb"] for r in audit.values())
    cases = dict(nominal_integrals={flavour:r["native_chart_fb"] for flavour,r in audit.items()},
                 repeated_integration_stress=upper)
    results = {}
    for name, rates in cases.items():
        positive = sum(rates[k]*positive_ratio[k] for k in rates)
        negative = positive - sum(rates.values())
        bounded = BoundedLeptonRate(DIRECT_EW, max(0.,other-negative), other+positive)
        exposures = []
        for old in fit["crossings"]:
            q = old["power_requested"]
            local = bounded.exposure(q, ALPHA)
            scan = bounded.exposure(q, ALPHA / len(model.mass))
            exposures.append(dict(power_requested=q, bounded_local=local, bounded_sufficient_global=scan,
                                  nominal_local_fb_inv=old["local_fb_inv"],
                                  nominal_sufficient_global_fb_inv=old["sufficient_bonferroni_fb_inv"]))
        results[name] = dict(all_in_peak_upper_fb=positive, negative_allowance_fb=negative, exposures=exposures)
    gamma = read_json(HERE / "full-qq-weighted-ew/simulated_ew_weighted-diphoton-sideband-scan.json")
    output = dict(source_audit=audit, repeat_stress_chart_limits_fb=upper, other_peak_background_fb=other,
                  max_replica_positive_to_signed_integral=positive_ratio,
                  mass_hypotheses=len(model.mass), cases=results,
                  diphoton_only_global_fb_inv=[r["global_luminosity_fb_inv"] for r in gamma["crossings"]])
    write_result(a.output, output)


if __name__ == "__main__":
    main()
