"""Project the student ggF ROOT sample with GEM's angular and mass windows."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import tarfile

import numpy as np
import uproot


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def project(dataset, spectra):
    manifest_path = dataset / "diphoton_samples.json"
    record = json.loads(manifest_path.read_text())["samples"]["signal_gg_h_aa"]
    file = dataset / record["var_file"]
    identity = digest(file)
    release = json.loads((dataset / "dataset.json").read_text())
    if identity != release["files"][record["var_file"]]["sha256"]:
        raise ValueError("Wrong signal tree")
    denominator = record["normalization_sum_weight"]
    inclusive = record["cross_section_pb"] * 1000 * record["weight_scale"]
    with uproot.open(file) as f:
        tree = f["Data2"]
        x = tree["variables"].array(library="np")
        weight = tree["eventweight"].array(library="np").ravel() * inclusive / denominator
        src = tree["sourceevent"].array(library="np").ravel().astype(int)
    total_sources = src.max() + 1
    selected = x[:, 9] >= 2
    x, w, source = x[selected], weight[selected], src[selected]
    mass, pt1, eta1, pt2, eta2, _, dphi, qt, _, _ = x.T
    if not np.allclose(mass**2, 2 * pt1 * pt2 * (np.cosh(eta1 - eta2) - np.cos(dphi)),
                       rtol=1.e-7, atol=1.e-5):
        raise ValueError("Inconsistent reconstructed mass")
    angles = {
        "collins_soper": 2 * pt1 * pt2 * np.sinh(eta1 - eta2) / (mass * np.hypot(mass, qt)),
        "boosted_plus_beam": 1 - 2 * pt1 * np.exp(-eta1) / (pt1 * np.exp(-eta1) + pt2 * np.exp(-eta2)),
        "boosted_minus_beam": 1 - 2 * pt1 * np.exp(eta1) / (pt1 * np.exp(eta1) + pt2 * np.exp(eta2)),
        "zero_recoil_eta_approximation": np.tanh((eta1 - eta2) / 2),
    }
    def source_weights(mask):
        return np.bincount(source[mask], weights=w[mask], minlength=total_sources)
    full = source_weights(np.ones(len(w), dtype=bool))
    def stat(t, previous):
        fraction = t.sum() / previous.sum()
        err_fraction = np.linalg.norm(t - fraction * previous) / previous.sum()
        return dict(rate_fb=float(t.sum()), source_mc_sigma_fb=float(np.linalg.norm(t)),
                    efficiency=float(fraction), efficiency_mc_sigma=float(err_fraction),
                    sources=int(np.count_nonzero(t)))
    obs, _ = np.histogram(mass, bins=np.arange(105., 161.), weights=w)
    with tarfile.open(spectra) as archive:
        fit = json.load(archive.extractfile("records/final_fit.json"))
    ref = np.asarray(fit["signal_per_bin_fb"])
    np.testing.assert_allclose(obs, ref, rtol=1.e-9, atol=1.e-8)
    result = dict(sample="signal_gg_h_aa", root_file=record["var_file"],
                  root_sha256=identity, manifest_sha256=digest(manifest_path),
                  spectra_sha256=digest(spectra), closure_max_abs_fb=float(np.max(np.abs(obs-ref))),
                  ihixs_record_sha256=record["ihixs_record_sha256"], inclusive_production_pb=record["cross_section_pb"],
                  br=record["weight_scale"], inclusive_rate_fb=inclusive, signed_denominator=denominator,
                  generated=record["shower_quality"]["attempted_events"], saved=record["shower_quality"]["saved_events"],
                  width_gev=.85, window_gev=[123.3, 126.7], selected=stat(full, full), angles={})
    peak = (mass >= 123.3) & (mass < 126.7)
    for name, cos in angles.items():
        if np.max(np.abs(cos)) > 1.00000001:
            raise ValueError("Invalid rest-frame angle")
        mask = abs(cos) < .7
        angular = source_weights(mask)
        window = source_weights(mask & peak)
        result["angles"][name] = dict(angular=stat(angular, full), window=stat(window, angular),
                                      historical_window_rate_fb=float(angular.sum() * .955))
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dataset", type=Path, default=Path("/home/shared/HiggsSSC/diphoton/ssc40-20261118"))
    p.add_argument("--spectra", type=Path, default=Path("discovery/data/spectra.tar.gz"))
    args = p.parse_args()
    json.dump(project(args.dataset, args.spectra), sys.stdout, indent=2, allow_nan=False)
    print()
