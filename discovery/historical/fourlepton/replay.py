"""Extract absolutely normalized historical GEM four-lepton spectra from archived showers."""

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
from itertools import groupby
import json
import math
from pathlib import Path
import subprocess

FLAVOURS = ("4e", "4mu", "2e2mu")


def read_candidate_bins(rows):
    """Preserve correlations of detector outcomes originating in the same event."""
    rates = defaultdict(float)
    covariance = defaultdict(float)
    for _, events in groupby(rows, key=lambda r: r["source"]):
        cells = defaultdict(float)
        for e in events:
            mass = float(e["mass_gev"])
            if 100 <= mass < 170:
                # Integer index = 0.5 GeV bins, three exclusive flavour categories.
                cell = (int(e["channel"]) - 1) * 140 + math.floor(2 * (mass - 100))
                cells[cell] += float(e["generator_weight"]) * float(
                    e["response_probability"]
                )
        for i, wi in cells.items():
            rates[i] += wi
            for j, wj in cells.items():
                if i <= j:
                    covariance[i, j] += wi * wj
    return rates, covariance


def extract(sample, executable, scratch):
    if sample["status"] != "complete" or sample["sqrt_s_gev"] != 40000:
        raise ValueError(f'Unexpected inputs for {sample["name"]}')
    roots = sample["shower_completion"]["artifacts"]["roots"]
    if len(roots) != 1:
        raise ValueError("Expected one shower per sample")
    root = Path(roots[0]["path"])
    if root.stat().st_size != roots[0]["size"]:
        raise ValueError(f"Archive size differs for {root}")
    output = scratch / (sample["name"] + ".csv")
    result = subprocess.run(
        [
            str(executable),
            str(root),
            str(sample["seeds"]["analysis"]),
            str(output),
            sample["root_file"],
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    audit = json.loads(result.stdout)
    before = sample["weight_sums"]["generated_raw"]
    if audit["entries"] != before["entries"] or any(
        not math.isclose(audit[k], before[k], rel_tol=1e-9, abs_tol=1e-8)
        for k in ("sumw", "sumw2")
    ):
        raise ValueError(f"Archive event-weight audit failed for {root}")
    norm = sample["normalization"]
    scale = 1000 * norm["target_cross_section_pb"] / norm["denominator_sumw"]
    with output.open() as f:
        rates, cov = read_candidate_bins(csv.DictReader(f))
    print(sample["name"], audit["entries"], flush=True)
    return {
        "shower_sha256_from_archive": roots[0]["sha256"],
        "seed": sample["seeds"]["analysis"],
        "sample": sample["name"],
        "category": sample["category"],
        "shower_entries": audit["entries"],
        "pre_shower_sumw": norm["denominator_sumw"],
        "post_shower_sumw": audit["sumw"],
        "target_fb": 1000 * norm["target_cross_section_pb"],
        "rates_fb": [[i, scale * w] for i, w in sorted(rates.items())],
        "source_covariance_fb2": [
            [i, j, scale**2 * v] for (i, j), v in sorted(cov.items())
        ],
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("manifest", type=Path)
    p.add_argument("executable", type=Path)
    p.add_argument("scratch", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--jobs", type=int, default=4)
    a = p.parse_args()
    m = json.loads(a.manifest.read_text())
    if (
        a.jobs < 1
        or m["detector_profile"] != "ssc"
        or m["collider"]["sqrt_s_tev"] != 40
    ):
        p.error("Expected a 40 TeV SSC archive and positive job count")
    a.scratch.mkdir(parents=True, exist_ok=True)
    if len({s["name"] for s in m["samples"]}) != len(m["samples"]):
        p.error("Duplicate sample names")
    with ThreadPoolExecutor(max_workers=a.jobs) as pool:
        samples = list(
            pool.map(
                lambda s: extract(s, a.executable.resolve(), a.scratch), m["samples"]
            )
        )
    product = {
        "selection": "GEM sec. 6.2, accepted OSSF pairing ranked by proximity of higher dilepton mass to mZ",
        "flavours": FLAVOURS,
        "mass_edges_gev": [100 + 0.5 * i for i in range(141)],
        "cell": "140*flavour_index + mass_bin_index, upper-triangular source covariance",
        "manifest_sha256": hashlib.sha256(a.manifest.read_bytes()).hexdigest(),
        "samples": samples,
    }
    a.output.write_text(
        json.dumps(product, separators=(",", ":"), allow_nan=False) + "\n"
    )
