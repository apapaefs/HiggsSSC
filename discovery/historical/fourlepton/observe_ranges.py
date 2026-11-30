"""Extend the checked pre-mass observables to the full source set, one disjoint range at a time."""

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import math
from pathlib import Path
import time

from observables import run_sample


def combine(sample, prefix_record, pieces, first_factor):
    output = dict(prefix_record)
    output["normalization_fb"] /= first_factor
    output["events"] = prefix_record["events"] + sum(r["events"] for r in pieces)
    output["candidate_sha256"] = None
    output["source_intervals"] = list(
        zip(
            [0] + [r["first"] for r in pieces],
            [pieces[0]["first"]] + [r["stop"] for r in pieces],
        )
    )
    output["interval_candidate_sha256"] = [prefix_record["candidate_sha256"]] + [
        r["candidate_sha256"] for r in pieces
    ]
    if (
        output["source_intervals"][0][0] != 0
        or output["source_intervals"][-1][1] != sample["shower_entries"]
        or any(
            a[1] != b[0]
            for a, b in zip(output["source_intervals"], output["source_intervals"][1:])
        )
    ):
        raise ValueError("Incomplete or repeated observable sources")
    output["observables"] = {}
    for var, original in prefix_record["observables"].items():
        rates, cov = defaultdict(float), defaultdict(float)
        for obs, scale in [(original, 1 / first_factor)] + [
            (r["observables"][var], 1.0) for r in pieces
        ]:
            for c, v in obs["rates_fb"]:
                rates[c] += v * scale
            for c, d, v in obs["source_covariance_fb2"]:
                cov[c, d] += v * scale**2
        output["observables"][var] = dict(
            rates_fb=sorted(rates.items()),
            source_covariance_fb2=[[c, d, v] for (c, d), v in sorted(cov.items())],
        )
    return output


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for v in (
        "manifest",
        "prefix_mass",
        "prefix_obs",
        "exe",
        "primary",
        "chunks",
        "full_mass",
        "work",
        "output",
    ):
        p.add_argument(v, type=Path)
    p.add_argument("--split", type=int, default=400000)
    p.add_argument("--chunk", type=int, default=120000)
    p.add_argument("--jobs", type=int, default=8)
    a = p.parse_args()
    a.work.mkdir(parents=True, exist_ok=True)
    prefix = json.loads(a.prefix_mass.read_text())["samples"]
    obs = json.loads(a.prefix_obs.read_text())
    raw = {r["name"]: r for r in json.loads(a.manifest.read_text())["samples"]}
    todo = []
    parts = defaultdict(list)
    for sample in prefix:
        if not sample.get("prefix"):
            continue
        name = sample["sample"]
        start = sample["prefix"]["stop_source"]
        selected = a.work / f"{name}-{start}-{a.split}.csv"
        with (a.primary / (name + ".csv")).open() as f, selected.open("w") as dst:
            dst.write(next(f))
            for line in f:
                idx = int(line.split(",", 1)[0])
                if idx >= a.split:
                    break
                if idx >= start:
                    dst.write(line)
            else:
                raise ValueError("Missing end of primary range")
        todo.append((name, start, a.split, selected, None))
        stop = sample["shower_entries"]
        for i in range(a.split, stop, a.chunk):
            j = min(stop, i + a.chunk)
            src = a.chunks / f"{name}-{i}-{j}.csv"
            todo.append((name, i, j, src, src.with_suffix(".json")))
    if len({x[0] for x in todo}) != 3:
        raise ValueError("Expected three qq samples")
    work = {}

    def project(name, i, j, file):
        label = f"{name}-{i}-{j}"
        s = raw[name]
        norm = s["normalization"]
        scale = 1000 * norm["target_cross_section_pb"] / norm["denominator_sumw"]
        data = run_sample(
            (
                label,
                s["category"],
                Path(s["shower_completion"]["artifacts"]["roots"][0]["path"]),
                file,
                s["seeds"]["analysis"],
                scale,
            ),
            a.exe.resolve(),
            a.work,
        )
        return dict(data, first=i, stop=j)

    with ThreadPoolExecutor(a.jobs) as pool:
        while todo or work:
            for task in todo.copy():
                name, i, j, file, receipt = task
                if receipt is not None and not receipt.exists():
                    continue
                work[pool.submit(project, name, i, j, file)] = name
                todo.remove(task)
            for f, name in list(work.items()):
                if f.done():
                    parts[name].append(f.result())
                    del work[f]
            if todo or work:
                time.sleep(5)
    mass = {r["sample"]: r for r in json.loads(a.full_mass.read_text())["samples"]}
    for index, record in enumerate(obs["samples"]):
        name = record["name"]
        if name not in parts:
            continue
        source = next(r for r in prefix if r["sample"] == name)
        item = combine(
            source,
            record,
            sorted(parts[name], key=lambda s: s["first"]),
            source["prefix"]["sampling_factor"],
        )
        item["candidate_sha256"] = hashlib.sha256(
            (a.chunks / (name + ".csv")).read_bytes()
        ).hexdigest()
        for flavour in range(3):
            ref = sum(
                v
                for k, v in mass[name]["rates_fb"]
                if k // 140 == flavour and 20 <= k % 140 < 120
            )
            for var, data in item["observables"].items():
                nbins = len(obs["edges_gev"][var]) - 1
                predicted = sum(v for k, v in data["rates_fb"] if k // nbins == flavour)
                if not math.isclose(ref, predicted, rel_tol=1e-10, abs_tol=1e-12):
                    raise ValueError(
                        f"Observable and mass yields disagree for {name} {var}"
                    )
        obs["samples"][index] = item
    a.output.write_text(json.dumps(obs, separators=(",", ":"), allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
