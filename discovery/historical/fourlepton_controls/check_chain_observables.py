"""Check GEM mass and selected observables for a nonempty later ROOT shard against one physical tree."""

import argparse
import csv
import hashlib
import json
import subprocess
import tempfile
from pathlib import Path

import ROOT


def compare_full(a):
    index = a.root.resolve()
    directory = index.parents[2]
    selected = a.selected.resolve()
    output = a.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    paths = (directory / "shower/chain-inputs.txt").read_text().splitlines()
    with tempfile.TemporaryDirectory() as scratch:
        physical = Path(scratch) / "single.root"
        with (output / "merge.log").open("w") as log:
            subprocess.run(
                ["hadd", "-f", str(physical), *(str(directory / p) for p in paths)],
                stdout=log,
                stderr=subprocess.STDOUT,
                check=True,
            )
        for label, root, binary in (
            ("single", physical, a.original),
            ("chain", index, a.corrected),
        ):
            subprocess.run(
                [
                    str(binary.resolve()),
                    str(root),
                    str(a.seed),
                    str(selected),
                    str(output / f"{label}-observables.csv"),
                ],
                cwd=directory,
                check=True,
            )
    reference = (output / "single-observables.csv").read_bytes()
    if reference != (output / "chain-observables.csv").read_bytes():
        raise ValueError("Full single-tree and TChain observable rows differ")
    with selected.open() as f:
        mass_rows = [r for r in csv.DictReader(f) if 110 <= float(r["mass_gev"]) < 160]
    with (output / "chain-observables.csv").open() as f:
        obs_rows = list(csv.DictReader(f))
    keys = ("source", "channel", "mass_gev", "generator_weight", "response_probability")
    if sorted(tuple(r[k] for k in keys) for r in mass_rows) != sorted(
        tuple(r[k] for k in keys) for r in obs_rows
    ):
        raise ValueError(
            "Full GEM mass and selected-observable entries differ in the search range"
        )
    result = {
        "native_root_blocks": len(paths),
        "scan_mass_range_gev": [110, 160],
        "accepted_candidate_rows": len(obs_rows),
        "accepted_source_indices": len({r["source"] for r in obs_rows}),
        "both_observable_tables_sha256": hashlib.sha256(reference).hexdigest(),
    }
    (output / "comparison.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result), flush=True)


def check(a):
    folder = a.output.resolve()
    folder.mkdir(parents=True, exist_ok=True)
    input_file = ROOT.TFile.Open(str(a.root.resolve()))
    data = input_file.Get("Data")
    count = data.GetEntries()
    split = count // 2
    chain = ROOT.TChain("Data")
    for i, (start, stop) in enumerate(((0, split), (split, count))):
        path = folder / f"component-{i}.root"
        output = ROOT.TFile.Open(str(path), "RECREATE")
        subset = data.CloneTree(0)
        for entry in range(start, stop):
            data.GetEntry(entry)
            subset.Fill()
        subset.Write()
        output.Close()
        chain.Add(str(path))
    chainfile = folder / "chain.root"
    output = ROOT.TFile.Open(str(chainfile), "RECREATE")
    chain.Write("Data")
    output.Close()
    input_file.Close()
    for tag, root, obs in (
        ("single", a.root.resolve(), a.original),
        ("chain", chainfile, a.corrected),
    ):
        selected = folder / f"{tag}-gem.csv"
        subprocess.run(
            [str(a.gem.resolve()), str(root), str(a.seed), str(selected)], check=True
        )
        subprocess.run(
            [
                str(obs.resolve()),
                str(root),
                str(a.seed),
                str(selected),
                str(folder / f"{tag}-observables.csv"),
            ],
            check=True,
        )
    for name in ("gem", "observables"):
        if (folder / f"single-{name}.csv").read_bytes() != (
            folder / f"chain-{name}.csv"
        ).read_bytes():
            raise ValueError(f"The chain changed the {name} CSV")
    with (folder / "chain-observables.csv").open() as f:
        later = [r for r in csv.DictReader(f) if int(r["source"]) >= split]
    if not later:
        raise ValueError(
            "The regression requires an accepted candidate in the second shard"
        )
    report = {
        "shower_entries": count,
        "second_shard_first_index": split,
        "matched_later_candidates": later,
        "matching_tables": ["gem", "observables"],
    }
    (folder / "comparison.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("root", "gem", "original", "corrected", "output"):
        parser.add_argument(k, type=Path)
    parser.add_argument("--seed", required=True, type=int)
    parser.add_argument(
        "--selected",
        type=Path,
        help="For an existing complete native TChain, compare every scan candidate with a temporary, physically merged ROOT file and the original observable executable.",
    )
    a = parser.parse_args()
    if a.selected:
        compare_full(a)
    else:
        check(a)
