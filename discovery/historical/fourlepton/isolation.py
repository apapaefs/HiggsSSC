"""Compare R=0.30 and 0.35 isolation on identical showered signal events."""

import argparse
from collections import defaultdict
import csv
import json
import math
from pathlib import Path
import subprocess


def source_weights(path):
    sums = defaultdict(float)
    with path.open() as stream:
        for e in csv.DictReader(stream):
            sums[e["source"]] += float(e["generator_weight"]) * float(
                e["response_probability"]
            )
    return sums


def compare(work, exe, m):
    d = work / f"shower{m}"
    out = d / "gem-cone030.csv"
    base = d / "gem.csv"
    if not base.exists():
        raise FileNotFoundError(f"Run shapes.py for {m} GeV first")
    subprocess.run(
        [
            str(exe),
            str(d / "events/signal.root"),
            str(899000 + m),
            str(out),
            "--cone",
            "0.30",
        ],
        check=True,
        stdout=subprocess.DEVNULL,
    )
    large = source_weights(base)
    small = source_weights(out)
    den = sum(small.values())
    ratio = sum(large.values()) / den
    error = (
        math.sqrt(
            sum((large[k] - ratio * small[k]) ** 2 for k in set(large) | set(small))
        )
        / den
    )
    return {"mass_gev": m, "ratio_R035_over_R030": ratio, "paired_mc_error": error}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("campaign", type=Path)
    p.add_argument("executable", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    rows = [
        compare(a.campaign.resolve(), a.executable.resolve(), m) for m in (125, 140)
    ]
    a.output.write_text(json.dumps(rows, indent=2, allow_nan=False) + "\n")
