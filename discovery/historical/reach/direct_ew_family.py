"""Test the native EW template against the published common photon and EW threshold."""

import argparse
from copy import copy
from pathlib import Path

import numpy as np
from scipy.stats import norm

from ew_joint_shapes import sources
from excursion import estimate
from inputs import DIRECT_EW, HERE, read_json, write_result
from scan import ALPHA
from shape_scan import calibrate, solve
from sideband_scan import SidebandScan


def check(model, native, photon_shapes, release, toys):
    # Use the archived test statistic, including its background centering.
    # Change only the physical lepton means when drawing the native samples.
    alternative = copy(model)
    alternative.comp = [dict(c, b=d["b"]) for c,d in zip(model.comp, native.comp, strict=True)]
    lepton = [c["b"] for c in native.comp if c["idx"] == 1]
    crossings = release["robust_crossings"]
    z = norm.isf(.05 / (len(photon_shapes) * len(crossings)))
    checks = []
    for j, old in enumerate(crossings):
        lum = old["global_fb_inv"]
        threshold = old["score_threshold"]
        seed = 810312 + 10000 * j
        scores, _ = alternative.ensemble(lum, 2*toys, seed, True)
        power = float(np.mean(scores > threshold))
        se = np.sqrt(power*(1-power)/len(scores))
        tails = {}
        for i, (name, background) in enumerate(photon_shapes.items()):
            row = estimate(model, lum, threshold, toys, seed+1+i,
                           gamma_background=background, lepton_background=lepton)
            row["simultaneous_upper_mc"] = row["probability"] + z*row["mc_se"]
            tails[name] = row
        worst = max(tails, key=lambda name: tails[name]["simultaneous_upper_mc"])
        power_shift = abs(old["checked_power"] - power)
        checks.append(dict(target=old["target"], global_fb_inv=lum, design_months=old["design_months"],
                           score_threshold=threshold, native_power=power, native_power_mc_se=se,
                           archived_weighted_power=old["checked_power"], worst_upper_model=worst,
                           all_native_nulls_below_target=bool(tails[worst]["simultaneous_upper_mc"] <= ALPHA),
                           native_power_shift_resolved=bool(power_shift > max(.005, 3*np.hypot(se, old["power_mc_se"]))),
                           native_null_checks=tails))
    return checks, alternative


def measure_power(model, lum, threshold, toys, seed):
    scores, _ = model.ensemble(lum, toys, seed, True)
    power = float(np.mean(scores > threshold))
    return dict(probability=power, mc_se=np.sqrt(power*(1-power)/toys), toys=toys, seed=seed)


def nearby_exposure(model, alternative, upper, gamma, toys):
    lum = 4.62
    leptons = [c["b"] for c in alternative.comp if c["idx"] == 1]
    envelope = np.maximum(upper, leptons)
    if np.any(model.weights[:,2] < 0):
        raise ValueError("The cell-wise lepton envelope requires a monotone score")
    hypotheses = {key: dict(gamma_background=y, lepton_background=envelope) for key,y in gamma.items()}
    calibrated, limiter = calibrate(model, lum, hypotheses, toys, 957283)
    # Include a fixed score margin before the independent 21-model validation.
    threshold = calibrated + .035
    z = norm.isf(.05 / len(gamma))
    checks = {}
    for i,(key,background) in enumerate(hypotheses.items()):
        r = estimate(model, lum, threshold, toys, 961439+i, **background)
        r["simultaneous_upper_mc"] = r["probability"] + z*r["mc_se"]
        checks[key] = r
    worst = max(checks, key=lambda key: checks[key]["simultaneous_upper_mc"])
    return dict(global_fb_inv=lum, design_months=1.2*lum, calibrated_score_threshold=calibrated,
                score_margin=.035, score_threshold=threshold, calibration_seed=957283,
                calibration_limiting_model=limiter, worst_upper_model=worst, null_checks=checks,
                all_envelope_nulls_below_target=bool(checks[worst]["simultaneous_upper_mc"] <= ALPHA),
                native_power=measure_power(alternative, lum, threshold, 16*toys, 973047))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    a = parser.parse_args()
    native = SidebandScan("combined", DIRECT_EW)
    release = read_json(HERE / "full-qq-weighted-ew/ew-photon-common-threshold.json")
    model, _, upper, gamma, manifest = sources()
    if manifest != release["input_fingerprints"] or list(gamma) != release["photon_spectra"]:
        raise ValueError("Common score or published background models changed")
    toys = release["toy_count"]
    checks, alternative = check(model, native, gamma, release, toys)
    for j,row in enumerate(checks):
        seed = 815393 + 100*j
        row["high_stat_weighted_power"] = measure_power(model, row["global_fb_inv"], row["score_threshold"], 16*toys, seed)
        row["high_stat_native_power"] = measure_power(alternative, row["global_fb_inv"], row["score_threshold"], 16*toys, seed)
    needs_update = any(not r["all_native_nulls_below_target"] or r["native_power_shift_resolved"] for r in checks)
    updated = []
    if needs_update:
        # All four-lepton score coefficients are nonnegative. Increasing
        # each flavour/mass cell to its upper value covers every member.
        if np.any(model.weights[:,2] < 0):
            raise ValueError("Lepton cell envelope does not bound this score")
        leptons = [c["b"] for c in native.comp if c["idx"] == 1]
        envelope = np.maximum(upper, leptons)
        hypotheses = {key: dict(gamma_background=values, lepton_background=envelope) for key,values in gamma.items()}
        updated = [solve(alternative, row["target"], hypotheses, row["global_fb_inv"], toys, 879191 + 1000*i)
                   for i,row in enumerate(checks)]
    result = dict(direct_scan_input_sha256=native.fingerprint(), frozen_input_fingerprints=manifest,
                  toys_per_native_null=toys, native_power_toys=2*toys, global_p_target=ALPHA,
                  simultaneous_upper_mc="One-sided 95% normal Monte Carlo bounds, Bonferroni over 21 spectra and both exposures",
                  frozen_thresholds=checks, enlarged_envelope_crossings=updated,
                  supported_exposure_check=nearby_exposure(model, alternative, upper, gamma, toys))
    write_result(a.output, result)


if __name__ == "__main__":
    main()
