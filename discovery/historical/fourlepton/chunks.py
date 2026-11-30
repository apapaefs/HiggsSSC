"""Finish native quark replays in disjoint ROOT entry ranges with the original detector seeds."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import math
from pathlib import Path
import shutil
import subprocess

import numpy as np
import uproot

from replay import read_candidate_bins


def process_range(task):
    sample, exe, out, first, stop = task
    filename = out / f"{sample['name']}-{first}-{stop}.csv"
    receipt = filename.with_suffix(".json")
    if not receipt.is_file():
        parent = sample["shower_completion"]["artifacts"]["roots"][0]
        if Path(parent["path"]).stat().st_size != parent["size"]:
            raise ValueError("Shower file changed")
        run = subprocess.run(
            [
                str(exe),
                parent["path"],
                str(sample["seeds"]["analysis"]),
                str(filename),
                "--range",
                str(first),
                str(stop),
            ],
            check=True,
            text=True,
            capture_output=True,
        )
        audit = json.loads(run.stdout)
        if (audit["first"], audit["stop"], audit["entries"]) != (
            first,
            stop,
            stop - first,
        ):
            raise ValueError("Incomplete source interval")
        receipt.write_text(json.dumps(audit) + "\n")
    print(sample["name"], first, stop, flush=True)
    return first, stop, filename, json.loads(receipt.read_text())


def merge(sample, prefix, chunks, src_dir, dst_dir, entry):
    name = sample["name"]
    with uproot.open(sample["root_file"]) as f:
        src = f["SourceEvents"]
        ids = src["source_index"].array(entry_stop=prefix, library="np")
        if not np.array_equal(ids, np.arange(prefix)):
            raise ValueError("Invalid source IDs of first interval")
        weights = src["generator_weight"].array(entry_stop=prefix, library="np")
    sumw = weights.sum()
    sumw2 = np.dot(weights, weights)
    merged = dst_dir / (name + ".csv")
    with merged.open("w") as dst, (src_dir / (name + ".csv")).open() as src:
        hdr = next(src)
        dst.write(hdr)
        previous = -1
        for line in src:
            event = int(line.split(",", 1)[0])
            if event < previous:
                raise ValueError("Unordered primary replay")
            if event >= prefix:
                break
            previous = event
            dst.write(line)
        else:
            raise RuntimeError("Primary replay has not finished first interval")
        next_source = prefix
        for first, stop, filename, audit in sorted(chunks):
            if first != next_source:
                raise ValueError("Uncovered or double counted source")
            next_source = stop
            sumw += audit["sumw"]
            sumw2 += audit["sumw2"]
            with filename.open() as inp:
                if next(inp) != hdr:
                    raise ValueError("Incompatible candidate schema")
                previous = first
                for line in inp:
                    source = int(line.split(",", 1)[0])
                    if not previous <= source < stop:
                        raise ValueError("Invalid candidate source")
                    previous = source
                    dst.write(line)
    info = sample["weight_sums"]["generated_raw"]
    if next_source != info["entries"] or not all(
        math.isclose(x, info[k], rel_tol=1e-9, abs_tol=1e-8)
        for x, k in ((sumw, "sumw"), (sumw2, "sumw2"))
    ):
        raise ValueError("Full-shower normalization failed")
    with merged.open() as r:
        rates, cov = read_candidate_bins(csv.DictReader(r))
    normalization = entry["target_fb"] / entry["pre_shower_sumw"]
    entry.update(
        evaluated_shower_entries=next_source,
        post_shower_sumw=sumw,
        rates_fb=[[i, normalization * v] for i, v in sorted(rates.items())],
        source_covariance_fb2=[
            [i, j, normalization**2 * v] for (i, j), v in sorted(cov.items())
        ],
    )
    entry.pop("prefix", None)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("manifest", "reference", "executable", "primary", "scratch", "output"):
        p.add_argument(k, type=Path)
    p.add_argument("--from-entry", type=int, default=400000)
    p.add_argument("--chunk", type=int, default=120000)
    p.add_argument("--jobs", type=int, default=12)
    a = p.parse_args()
    a.scratch.mkdir(parents=True, exist_ok=True)
    manifest = {s["name"]: s for s in json.loads(a.manifest.read_text())["samples"]}
    product = json.loads(a.reference.read_text())
    tasks = []
    selected = {}
    for s in product["samples"]:
        name = s["sample"]
        if name.startswith("bkg_qq_"):
            n = s["shower_entries"]
            if not 0 < a.from_entry < n:
                raise ValueError("Invalid primary interval")
            selected[name] = s
            for start in range(a.from_entry, n, a.chunk):
                tasks.append(
                    (
                        manifest[name],
                        a.executable.resolve(),
                        a.scratch,
                        start,
                        min(n, start + a.chunk),
                    )
                )
        else:
            shutil.copyfile(a.primary / (name + ".csv"), a.scratch / (name + ".csv"))
            s.pop("prefix", None)
    if len(selected) != 3:
        raise ValueError("Quark continuum flavour coverage")
    with ThreadPoolExecutor(a.jobs) as workers:
        chunks = list(workers.map(process_range, tasks))
    for name, s in selected.items():
        merge(
            manifest[name],
            a.from_entry,
            [x for t, x in zip(tasks, chunks) if t[0]["name"] == name],
            a.primary,
            a.scratch,
            s,
        )
    product.pop("sampling", None)
    product.update(
        selection="GEM section 6.2, complete native shower replays with global source IDs",
        cell="140*flavour_index + mass_bin_index, upper-triangular source covariance",
    )
    a.output.write_text(
        json.dumps(product, separators=(",", ":"), allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
