"""Compare the minimum lepton pT threshold on the same independent historical ggF showers."""

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import math
from pathlib import Path
import subprocess


def weights(path):
    out = defaultdict(float)
    with path.open() as f:
        for r in csv.DictReader(f):
            out[int(r["source"])] += float(r["generator_weight"]) * float(
                r["response_probability"]
            )
    return out


def evaluate(job, base, exe):
    m, pt = job
    work = base / f"shower{m}"
    path = work / f"threshold-{pt}.csv"
    subprocess.run(
        [
            str(exe),
            str(work / "events/signal.root"),
            str(899000 + m),
            str(path),
            "--min-pt",
            str(pt),
        ],
        check=True,
        stdout=subprocess.DEVNULL,
    )
    baseline = weights(work / "gem.csv")
    test = weights(path)
    den = sum(baseline.values())
    ratio = sum(test.values()) / den
    error = (
        math.sqrt(
            sum((test[s] - ratio * baseline[s]) ** 2 for s in set(test) | set(baseline))
        )
        / den
    )
    return dict(
        mass_gev=m, minimum_lepton_pt_gev=pt, ratio_to_10gev=ratio, paired_mc_se=error
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("executable", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--workers", type=int, default=4)
    a = p.parse_args()
    with ThreadPoolExecutor(a.workers) as pool:
        rows = list(
            pool.map(
                lambda j: evaluate(j, a.work.resolve(), a.executable.resolve()),
                [(m, pt) for m in (120, 125, 140) for pt in (5, 8, 12, 15)],
            )
        )
    a.output.write_text(json.dumps(rows, indent=2, allow_nan=False) + "\n")
