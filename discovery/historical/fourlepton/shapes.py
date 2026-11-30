"""Project independent signal showers with the GEM response and measure the mass resolution."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import math
import random
import statistics
from pathlib import Path
import subprocess

from replay import FLAVOURS, read_candidate_bins


def quantile(xs, fraction):
    total = sum(w for x, w in xs)
    run = 0.0
    for x, w in sorted(xs):
        run += w
        if run >= fraction * total:
            return x
    raise ValueError("empty positive-weight sample")


def project(row, campaign, exe):
    mass = row["mass_gev"]
    directory = campaign / f"shower{mass}"
    root = directory / "events/signal.root"
    csv_path = directory / "gem.csv"
    analysis_seed = 899000 + mass
    proc = subprocess.run(
        [str(exe), str(root), str(analysis_seed), str(csv_path)],
        check=True,
        text=True,
        capture_output=True,
    )
    audit = json.loads(proc.stdout)
    if audit["entries"] != row["events"] or not math.isclose(
        audit["sumw"] ** 2, audit["entries"] * audit["sumw2"], rel_tol=1e-8
    ):
        raise ValueError(
            f"Expected complete uniform-weight signal at {mass} GeV: {audit}"
        )
    with csv_path.open() as f:
        candidates = list(csv.DictReader(f))
    rates, cov = read_candidate_bins(candidates)
    scale = row["width_corrected_born_ggf_4l_fb"] / audit["sumw"]
    flavours = {}
    for i, f in enumerate(FLAVOURS, 1):
        w_by_source = {}
        xs = []
        for e in candidates:
            if int(e["channel"]) != i:
                continue
            w = float(e["generator_weight"]) * float(e["response_probability"])
            xs.append((float(e["mass_gev"]), w))
            w_by_source[e["source"]] = w_by_source.get(e["source"], 0.0) + w
        # Bootstrap collision sources so alternative response hypotheses stay correlated.
        source_rows = [
            (
                int(e["source"]),
                float(e["mass_gev"]),
                float(e["generator_weight"]) * float(e["response_probability"]),
            )
            for e in candidates
            if int(e["channel"]) == i
        ]
        source_ids = sorted({r[0] for r in source_rows})
        generator = random.Random(617160 + 10 * mass + i)
        widths = []
        for _ in range(200):
            multipliers = {src: generator.expovariate(1.0) for src in source_ids}
            points = [(x, w * multipliers[src]) for src, x, w in source_rows]
            widths.append((quantile(points, 0.841345) - quantile(points, 0.158655)) / 2)
        flavours[f] = {
            "central68_mc_se_gev": statistics.stdev(widths),
            "selected_ggf_fb": sum(w_by_source.values()) * scale,
            "source_mc_se_fb": math.sqrt(sum(w * w for w in w_by_source.values()))
            * scale,
            "mass_median_gev": quantile(xs, 0.5),
            "central68_halfwidth_gev": (quantile(xs, 0.841345) - quantile(xs, 0.158655))
            / 2,
        }
    return {
        "mass_gev": mass,
        "seed": analysis_seed,
        "root_entries": audit["entries"],
        "cutflow_efficiencies": {
            key: value / audit["sumw"]
            for key, value in zip(
                (
                    "four_pt_eta",
                    "four_outside_crack",
                    "four_isolated",
                    "ossf_windows",
                    "lepton_id_and_trigger",
                ),
                audit["cutflow_sumw"],
            )
        },
        "shower_card_sha256": hashlib.sha256(
            (directory / "signal.in").read_bytes()
        ).hexdigest(),
        "selected": flavours,
        "rates_fb": [[i, scale * w] for i, w in sorted(rates.items())],
        "source_covariance_fb2": [
            [i, j, scale**2 * v] for (i, j), v in sorted(cov.items())
        ],
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("sdc_json", type=Path)
    p.add_argument("campaign", type=Path)
    p.add_argument("executable", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--masses", type=int, nargs="+")
    p.add_argument("--jobs", type=int, default=3)
    a = p.parse_args()
    rows = [
        r
        for r in json.loads(a.sdc_json.read_text())
        if a.masses is None or r["mass_gev"] in a.masses
    ]
    with ThreadPoolExecutor(max_workers=a.jobs) as pool:
        results = list(
            pool.map(
                lambda r: project(r, a.campaign.resolve(), a.executable.resolve()), rows
            )
        )
    a.output.write_text(
        json.dumps(results, separators=(",", ":"), allow_nan=False) + "\n"
    )
