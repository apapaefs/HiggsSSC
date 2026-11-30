"""Audit a fixed prefix of each long quark continuum replay at the joint normalization."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import uproot

from replay import FLAVOURS, read_candidate_bins


def project(s, archive, log, n):
    name = s["name"]
    q = name.startswith("bkg_qq_")
    full = s["weight_sums"]["generated_raw"]
    saved = full["entries"]
    with (archive / (name + ".csv")).open() as f:
        rows = []
        passed = False
        last = -1
        for row in csv.DictReader(f):
            i = int(row["source"])
            if i < last:
                raise ValueError("Unordered source")
            last = i
            if q and i >= n:
                passed = True
                break
            rows.append(row)
        if q and not passed:
            raise RuntimeError(f"Waiting for prefix in {name}")
        if not q and log.get(name) != saved:
            raise ValueError(f"Full replay has not completed {name}")
    rates, cov = read_candidate_bins(rows)
    factor = saved / n if q else 1.0
    norm = s["normalization"]
    scale = 1000 * norm["target_cross_section_pb"] * factor / norm["denominator_sumw"]
    audit = {}
    if q:
        with uproot.open(s["root_file"]) as f:
            ids = f["SourceEvents/source_index"].array(entry_stop=n, library="np")
            weights = f["SourceEvents/generator_weight"].array(
                entry_stop=n, library="np"
            )
        if not np.array_equal(ids, np.arange(n)):
            raise ValueError("Missing source in prefix")
        mean = full["sumw"] / saved
        sd = math.sqrt(max(0.0, full["sumw2"] / saved - mean**2) / n)
        pull = (np.mean(weights) - mean) / sd if sd else 0.0
        if abs(pull) > 5:
            raise ValueError("Quark weight mean differs from reference")
        audit = dict(
            first_source=0,
            stop_source=n,
            last_observed_source=last,
            prefix_sumw=weights.sum(),
            prefix_sumw2=np.dot(weights, weights),
            mean_weight_pull=pull,
            sampling_factor=factor,
        )
    return dict(
        sample=name,
        category=s["category"],
        target_fb=1000 * norm["target_cross_section_pb"],
        shower_entries=saved,
        pre_shower_sumw=norm["denominator_sumw"],
        seed=s["seeds"]["analysis"],
        shower_sha256_from_archive=s["shower_completion"]["artifacts"]["roots"][0][
            "sha256"
        ],
        evaluated_shower_entries=n if q else saved,
        prefix=audit,
        rates_fb=[[i, scale * v] for i, v in sorted(rates.items())],
        source_covariance_fb2=[
            [i, j, scale**2 * v] for (i, j), v in sorted(cov.items())
        ],
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("manifest", "archive", "completed_log", "output"):
        p.add_argument(name, type=Path)
    p.add_argument("--count", type=int, default=200000)
    a = p.parse_args()
    data = a.manifest.read_bytes()
    manifest = json.loads(data)
    sizes = dict(
        (v[0], int(v[1]))
        for line in a.completed_log.read_text().splitlines()
        if len(v := line.split()) == 2
    )
    with ThreadPoolExecutor(4) as pool:
        rows = list(
            pool.map(
                lambda s: project(s, a.archive, sizes, a.count), manifest["samples"]
            )
        )
    if len(rows) != 27 or sum(bool(r["prefix"]) for r in rows) != 3:
        raise ValueError("Incomplete process list")
    a.output.write_text(
        json.dumps(
            dict(
                flavours=FLAVOURS,
                mass_edges_gev=[100 + i * 0.5 for i in range(141)],
                manifest_sha256=hashlib.sha256(data).hexdigest(),
                sampling="First fixed number of saved showers for each quark continuum sample; multiply its event weights by total saved / prefix size. The complete pre-shower denominator includes the measured shower losses. Ordered LHE events assumed exchangeable; mean weight independently checked. All 24 other samples use their full event sets.",
                samples=rows,
            ),
            separators=(",", ":"),
            allow_nan=False,
        )
        + "\n"
    )
