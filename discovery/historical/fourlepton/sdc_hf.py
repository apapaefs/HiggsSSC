"""Check SDC's event-level 1/100 heavy-flavour isolation prescription on independent showers."""

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess


def evaluate(directory, executable):
    name = directory.parent.name
    (path,) = list((directory / "provenance").glob("*-manifest_ssc.json"))
    data = path.read_bytes()
    if not path.name.startswith(hashlib.sha256(data).hexdigest()):
        raise ValueError("Control manifest checksum mismatch")
    manifest = json.loads(data)
    sample = manifest["samples"][0]
    partition = manifest["reducible_control_partition"]
    norm = sample["normalization"]
    root = directory / "raw/events" / name / "herwig/events" / (name + ".root")
    if (
        root.stat().st_size
        != sample["shower_completion"]["artifacts"]["roots"][0]["size"]
        or sample["decay_bias"]["enabled"]
        or partition["events"] != 10000
        or not math.isclose(norm["denominator_sumw"], 10000)
    ):
        raise ValueError("Unexpected control normalization")
    run = subprocess.run(
        [str(executable), str(root)], capture_output=True, text=True, check=True
    )
    totals = {m: [0.0, 0.0] for m in (120, 130, 140)}
    for e in csv.DictReader(run.stdout.splitlines()):
        mass = float(e["mass_gev"])
        weight = float(e["weight"])
        for m, stats in totals.items():
            sigma = m / 140 * math.sqrt((0.8**2 + 1.9**2 + 0.5**2) / 2)
            p = 0.5 * (
                math.erf((m + 2 * sigma - mass) / (math.sqrt(2) * sigma))
                - math.erf((m - 2 * sigma - mass) / (math.sqrt(2) * sigma))
            )
            contribution = (
                p
                * weight
                * 10000
                * norm["target_cross_section_pb"]
                * 0.01
                * 0.85**3
                * 0.95
            )
            stats[0] += contribution
            stats[1] += contribution**2
    return name, partition["index"], totals


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("controls", type=Path)
    p.add_argument("executable", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--shards", type=int, default=10)
    p.add_argument("--jobs", type=int, default=2)
    a = p.parse_args()
    if not 1 <= a.shards <= 100:
        p.error("Use 1 to 100 independent shards")
    names = ("bkg_ttbar", "bkg_zbb_ee", "bkg_zbb_mumu")
    jobs = [a.controls / name / f"{i:05d}" for name in names for i in range(a.shards)]
    with ThreadPoolExecutor(max_workers=a.jobs) as pool:
        results = list(
            pool.map(lambda path: evaluate(path, a.executable.resolve()), jobs)
        )
    out = []
    for name in names:
        for mass in (120, 130, 140):
            values = [row[2][mass] for row in results if row[0] == name]
            n = 10000 * a.shards
            out.append(
                {
                    "sample": name,
                    "generated": n,
                    "mass_gev": mass,
                    "events_10fb": sum(r[0] for r in values) / n,
                    "source_mc_error": math.sqrt(sum(r[1] for r in values)) / n,
                }
            )
    a.output.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
