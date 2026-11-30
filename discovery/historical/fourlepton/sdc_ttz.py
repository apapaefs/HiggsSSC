"""Apply the SDC continuum windows to the independent dileptonic ttZ+jets sample."""

import argparse
import csv
import json
import math
from pathlib import Path
import subprocess

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("sample", type=Path)
    p.add_argument("executable", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    g = json.loads((a.sample / "generation.json").read_text())
    result = subprocess.run(
        [str(a.executable.resolve()), str(a.sample / "shower/events/signal.root")],
        capture_output=True,
        text=True,
        check=True,
    )
    rows = list(csv.DictReader(result.stdout.splitlines()))
    output = []
    for m in (120, 130, 140):
        sigma = m / 140 * math.sqrt((0.8**2 + 1.9**2 + 0.5**2) / 2)
        weights = []
        for row in rows:
            mass = float(row["mass_gev"])
            prob = 0.5 * (
                math.erf((m + 2 * sigma - mass) / (math.sqrt(2) * sigma))
                - math.erf((m - 2 * sigma - mass) / (math.sqrt(2) * sigma))
            )
            weights.append(
                prob
                * float(row["weight"])
                * 10000
                * g["cross_section_pb"]
                / g["generated"]
                * 0.85**3
                * 0.95
            )
        output.append(
            dict(
                sample="ttz",
                mass_gev=m,
                events_10fb=sum(weights),
                source_mc_error=math.sqrt(sum(w * w for w in weights)),
                source_sha256=g["source_sha256"],
                generated=g["generated"],
            )
        )
    a.output.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")
