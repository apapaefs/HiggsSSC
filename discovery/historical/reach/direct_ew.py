"""Refit the combined discovery reach with three independently generated EW 4l+2j spectra."""

import argparse
from copy import copy
import hashlib
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

from ew_covariance import components
from inputs import (DIRECT_EW, DIRECT_EW_ACCEPTED_CHART, DIRECT_EW_DIAGNOSTIC, DIRECT_EW_PEAK, DIRECT_EW_PILOT_NORM,
                    HERE, fourlepton_files, physical, read_json, write_result)
from scan import ALPHA
from sideband_scan import SidebandScan


REFERENCE = "simulated_ew_weighted"
BASELINE = HERE / "full-qq-weighted-ew" / (REFERENCE + "-combined-sideband-scan.json")
FAMILY = BASELINE.with_name("ew-photon-common-threshold.json")
REPEAT_SEEDS = (871301, 971301)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_inputs(models, packs):
    reference, direct = models
    # The two projected EW templates may differ. Everything else in the
    # comparison, including all seven production modes, must be identical.
    np.testing.assert_array_equal(reference.mass, direct.mass)
    np.testing.assert_array_equal(reference.side_mask, direct.side_mask)
    np.testing.assert_array_equal(reference.ref, direct.ref)
    np.testing.assert_array_equal(reference.onoff.bb, direct.onoff.bb)
    for a, b in zip(reference.comp, direct.comp, strict=True):
        if a["name"] != b["name"]:
            raise ValueError("Mismatch in exclusive channel labels")
        for key in ("s", "edges", "lo", "hi"):
            np.testing.assert_array_equal(a[key], b[key])
        if a["name"] == "diphoton":
            np.testing.assert_array_equal(a["b"], b["b"])
    def other_sources(pack):
        return {row["generation"]["name"]: row for row in pack["prompt_samples"]
                if not row["generation"]["name"].startswith("ew4ljj_")}
    if other_sources(packs[0]) != other_sources(packs[1]):
        raise ValueError("One of the five other prompt processes changed")
    if packs[0]["control_samples"] != packs[1]["control_samples"]:
        raise ValueError("The reducible control inputs changed")


def selected_ew(model, pack):
    ew, event, hard, _ = components(pack)
    mask = np.concatenate([c["mask"][model.anchor] for c in model.comp if c["idx"] == 1])
    # The deposited source covariance already groups detector replicas.
    # The weighted estimator has additional shared hard integration nuisances.
    variance = float(mask @ event @ mask)
    result = dict(rate_fb=float(mask @ ew), source_mc_se_fb=np.sqrt(variance),
                  fitted_total_fourlepton_background_fb=float(model.b[model.anchor,1]))
    if pack["scope"] == "full_madgraph_ew_importance":
        result["shared_importance_normalization_se_fb"] = np.sqrt(float(mask @ hard @ mask))
        by_source = {}
        for row in pack["prompt_samples"]:
            name = row["generation"]["name"]
            if name.startswith("ew4ljj_"):
                rate = sum(v for i,v in row["rates_fb"] if mask[i])
                var = sum(v*(1 if i==j else 2) for i,j,v in row["source_covariance_fb2"] if mask[i] and mask[j])
                by_source[name] = dict(selected_fb=rate, source_mc_se_fb=np.sqrt(var))
        result["by_generated_flavour"] = by_source
    elif pack["scope"].startswith("complete_independent"):
        sources = {r["generation"]["name"]: r["fit_125"] for r in pack["prompt_samples"]
                   if r["generation"]["name"].startswith("ew4ljj_")}
        np.testing.assert_allclose([sum(s["selected_fb"] for s in sources.values()),
                                    np.sqrt(sum(s["source_mc_se_fb"]**2 for s in sources.values()))],
                                   [result["rate_fb"], result["source_mc_se_fb"]], rtol=1e-9, atol=1e-15)
        result["by_generated_flavour"] = sources
        result["separate_integration_diagnostics"] = {r["generation"]["name"]:r["chart_uncertainty_diagnostics"]["fit-125"]
            for r in pack["prompt_samples"] if "chart_uncertainty_diagnostics" in r}
    return result


def signed_projection(model, pack, archive):
    shape = (len(pack["flavours"]), len(pack["mass_edges_gev"]) - 1)
    raw = np.zeros(shape)
    irreducible = [r for r in archive["samples"] if r["category"] == "irreducible"]
    for row in [*irreducible, *pack["prompt_samples"]]:
        for cell, rate in row["rates_fb"]:
            raw.flat[cell] += rate
    ew, _, _, separate = components(pack)
    negative_ew = {name: {"negative_cells": int((y<0).sum()), "negative_sum_fb": float(y[y<0].sum())}
                   for name,y in {"sum": ew, **separate}.items()}
    total = {}
    for channel, spectrum in zip((c for c in model.comp if c["idx"] == 1), raw, strict=True):
        projected, deficit = physical(spectrum, channel["edges"])
        np.testing.assert_allclose(projected, channel["b"], atol=1e-15, rtol=1e-12)
        if np.any(channel["b"] < 0):
            raise ValueError("Negative Poisson background mean in the combined fit")
        delta = projected - spectrum
        total[channel["name"]] = dict(raw_negative_cells=int((spectrum<0).sum()), negative_deficit_fb=deficit,
                                      peak_projection_change_fb=float(delta @ channel["mask"][model.anchor]),
                                      largest_absolute_bin_change_fb=float(np.abs(delta).max()))
    return dict(signed_ew_bins=negative_ew, total_background_projection=total)


def previous_family_coverage(model):
    envelope = read_json(FAMILY)
    upper = np.asarray(envelope["upper_lepton_cell_rates_fb"])
    digest = hashlib.sha256(np.round(upper.astype("<f8"),10).tobytes()).hexdigest()
    if digest != envelope["input_fingerprints"]["upper_lepton_cell_sha256"]:
        raise ValueError("Published EW envelope failed its fingerprint check")
    outside = []
    for channel, limit in zip((c for c in model.comp if c["idx"] == 1), upper, strict=True):
        delta = channel["b"] - limit
        used = channel["mask"].any(axis=0)
        for i in np.flatnonzero(used & (delta > 1e-14)):
            outside.append(dict(flavour=channel["name"], mass_low_gev=channel["edges"][i],
                                mass_high_gev=channel["edges"][i+1], excess_fb=delta[i]))
    return dict(covered_in_every_tested_cell=not outside, cells_above_previous_envelope=outside)


def calibration_repeats(models, baseline, updated):
    """Measure solver scatter under matched settings at independent calibration seeds."""
    rows = []
    for seed in (baseline["seed"], *REPEAT_SEEDS):
        for i, target in enumerate((.5, .9)):
            if seed == baseline["seed"]:
                fits = [result["crossings"][i] for result in (baseline, updated)]
            else:
                fits = [model.crossing(target, baseline["toys"], seed + 100*i) for model in models]
            old, new = [fit["global_luminosity_fb_inv"] for fit in fits]
            rows.append(dict(seed=seed, requested_power=target, weighted_fb_inv=old,
                             direct_fb_inv=new, delta_fb_inv=new-old))
    return dict(toys_per_calibration=baseline["toys"], crossings=rows)


def native_stresses(nominal, pack, fit):
    """Refit the scan for the native peak covariance and alternate chart normalizations."""
    rows = {}
    for scenario in (*DIRECT_EW_PEAK, DIRECT_EW_PILOT_NORM, *DIRECT_EW_ACCEPTED_CHART):
        model = SidebandScan("combined", scenario)
        other_path = fourlepton_files(scenario)[1]
        other = read_json(other_path)
        verify_inputs([nominal, model], [pack, other])
        if scenario == DIRECT_EW_PILOT_NORM:
            def hard_sources(data):
                return {r["generation"]["name"]: r["generation"]["source_sha256"] for r in data["prompt_samples"]}
            if hard_sources(other) != hard_sources(pack):
                raise ValueError("Pilot chart integrals require the same native events as the primary fit")
        crossings = [model.crossing(target, fit["toys"], fit["seed"]+100*i)
                     for i,target in enumerate((.5,.9))]
        rows[scenario] = dict(input_sha256=sha(other_path), scan_input_sha256=model.fingerprint(),
                              background_125_fb=model.b[model.anchor].tolist(),
                              delta_fourlepton_125_fb=float(model.b[model.anchor,1] - nominal.b[nominal.anchor,1]),
                              crossings=crossings)
    mixed = next(r for r in pack["prompt_samples"] if r["generation"]["name"] == "ew4ljj_mixed")
    generated = mixed["generation"]["generated"]
    if (mixed["fit_125"]["candidate_sources"] != 0 or
            mixed["source_audit"]["unique_matched_events"] != generated or
            mixed["generation"].get("weight_table_sha256")):
        raise ValueError("Mixed-flavour zero-success bound requires fully audited unweighted source events")
    # An individual source contributes at most its hard-event weight. The
    # probability of any selected response bounds the efficiency above.
    upper_probability = -np.expm1(np.log(.05)/generated)
    upper_fb = 1000 * mixed["generation"]["cross_section_pb"] * upper_probability
    limit_model = copy(nominal.onoff)
    limit_model.b4 += upper_fb
    local = []
    for old in fit["crossings"]:
        target = old["power_requested"]
        high = limit_model.exposure(target, ALPHA)["luminosity_fb_inv"]
        local.append(dict(power_requested=target, nominal_fb_inv=old["local_fb_inv"],
                          luminosity_at_upper_background_fb_inv=high, delta_fb_inv=high-old["local_fb_inv"],
                          delta_design_months=1.2*(high-old["local_fb_inv"])))
    zero = dict(unweighted_mixed_sources=generated, source_successes=0, confidence_level=.95,
                upper_acceptance=upper_probability, upper_selected_fb=upper_fb,
                nominal_fourlepton_background_fb=nominal.onoff.b4, upper_fourlepton_background_fb=limit_model.b4,
                fixed_mass_local_crossings=local)
    return dict(toys_per_calibration=fit["toys"], seed=fit["seed"], variations=rows,
                mixed_zero_count_fixed_mass=zero)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--diagnostic-spectra", type=Path, help="Compare audited, incomplete native cohorts")
    args = parser.parse_args()
    scenario = DIRECT_EW
    if args.diagnostic_spectra:
        if args.output is None or args.output.resolve() == HERE / "direct-ew":
            parser.error("A separate --output directory is required for the short-cohort diagnostic")
        scenario = DIRECT_EW_DIAGNOSTIC
        os.environ["SSC_DIRECT_EW_DIAGNOSTIC"] = str(args.diagnostic_spectra.resolve())
    args.output = args.output or HERE / "direct-ew"
    args.output.mkdir(parents=True, exist_ok=True)
    weighted_archive, weighted_prompt = fourlepton_files(REFERENCE)
    direct_archive, direct_prompt = fourlepton_files(scenario)
    if weighted_archive.resolve() != direct_archive.resolve():
        raise ValueError("Weighted and native refits require the same full continuum and signal archive")
    models = [SidebandScan("combined", name) for name in (REFERENCE, scenario)]
    packs = [read_json(path) for path in (weighted_prompt, direct_prompt)]
    verify_inputs(models, packs)
    baseline = read_json(BASELINE)
    if models[0].fingerprint() != baseline["scan_input_sha256"]:
        raise ValueError("Weighted baseline differs from the archived fit")
    fit = args.output / "combined-sideband-scan.json"
    subprocess.run([sys.executable, str(HERE / "sideband_scan.py"), "--scenario", scenario,
                    "--channel", "combined", "--seed", str(baseline["seed"]), "--toys", str(baseline["toys"]),
                    "--output", str(fit)], check=True)
    tail = args.output / "independent-tail.json"
    subprocess.run([sys.executable, str(HERE / "excursion.py"), str(fit), "--toys", "15000",
                    "--seed", "359012", "--output", str(tail)], check=True)
    updated = read_json(fit)
    if models[1].fingerprint() != updated["scan_input_sha256"]:
        raise ValueError("Native fit used different spectra")
    crossings = []
    for old, new in zip(baseline["crossings"], updated["crossings"], strict=True):
        if old["power_requested"] != new["power_requested"]:
            raise ValueError("Cannot compare different discovery probabilities")
        delta = new["global_luminosity_fb_inv"] - old["global_luminosity_fb_inv"]
        crossings.append(dict(power_requested=old["power_requested"], weighted_fb_inv=old["global_luminosity_fb_inv"],
                              direct_fb_inv=new["global_luminosity_fb_inv"], delta_fb_inv=delta,
                              delta_percent=100 * delta / old["global_luminosity_fb_inv"],
                              delta_design_months=1.2 * delta,
                              local_delta_fb_inv=new["local_fb_inv"] - old["local_fb_inv"]))
    paths = dict(weighted_result=BASELINE, prior_null_family=FAMILY, signal_and_qq_archive=direct_archive,
                 weighted_prompt=weighted_prompt, direct_prompt=direct_prompt,
                 direct_result=fit, independent_tail=tail)
    archive = read_json(direct_archive)
    comparison = dict(native_scope=packs[1]["scope"], input_and_result_sha256={k:sha(p) for k,p in paths.items()},
                      selected_ew_125={name:selected_ew(model, pack) for name, model, pack in
                                       zip(("weighted","direct"), models, packs, strict=True)},
                      signed_background_audit={name:signed_projection(model,pack,archive) for name,model,pack in
                                               zip(("weighted","direct"), models,packs,strict=True)},
                      global_crossings=crossings, prior_family_envelope=previous_family_coverage(models[1]))
    write_result(args.output / "comparison.json", comparison)
    if scenario == DIRECT_EW:
        subprocess.run([sys.executable, str(HERE / "direct_ew_family.py"), "--output",
                        str(args.output / "common-threshold.json")], check=True)
        write_result(args.output / "chart-and-peak-stress.json", native_stresses(models[1], packs[1], updated))
        write_result(args.output / "calibration-repeats.json", calibration_repeats(models, baseline, updated))
        subprocess.run([sys.executable, str(HERE / "direct_ew_chart.py"), "--fit", str(fit), "--output",
                        str(args.output / "chart-acceptance-bound.json")], check=True)


if __name__ == "__main__":
    main()
