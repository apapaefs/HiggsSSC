"""Deposit complete uncut hard events, auxiliary proposal cards and weighted shower records for students."""

import argparse
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "fourlepton"))
from publish import publish

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("work", "proposal_archive", "compact", "destination"):
        p.add_argument(k, type=Path)
    p.add_argument("--version", required=True)
    a = p.parse_args()
    files = {}
    for name in ("inputs", "tail-inputs", "extra-inputs"):
        inputs = a.work / name
        results = a.work / name.replace("inputs", "results")
        for hard in sorted(inputs.glob("*/hard.json")):
            case = hard.parent.name
            receipt = results / case / "audit.json"
            if not receipt.is_file():
                raise ValueError(f"Missing final shower audit for {case}")
            prefix = "weighted-ew/accepted-inputs/" + case + "/"
            for f in (
                "hard.json",
                "normalization.json",
                "target.lhe.gz",
                "weights.npz",
            ):
                files[prefix + f] = hard.parent / f
            for f in (
                "audit.json",
                "gem.csv",
                "observables.csv",
                "selected.npz",
                "shower/signal.in",
                "shower/signal.out",
                "shower/shower.log",
                "shower/events/signal.root",
            ):
                files[prefix + f] = results / case / f
            for extra in (results / case).glob("retry-*"):
                if extra.is_file():
                    files[prefix + extra.name] = extra
                elif extra.name.endswith("-shower"):
                    for item in (
                        "signal.in",
                        "signal.out",
                        "shower.log",
                        "events/signal.root",
                    ):
                        files[prefix + extra.name + "/" + item] = extra / item
    for source in a.proposal_archive.rglob("*"):
        if source.is_file():
            files[
                "weighted-ew/proposals/" + str(source.relative_to(a.proposal_archive))
            ] = source
    for source in a.compact.rglob("*"):
        if source.is_file():
            files["weighted-ew/products/" + str(source.relative_to(a.compact))] = source
    if len([n for n in files if n.endswith("/target.lhe.gz")]) < 15:
        raise ValueError("Missing nominal shower inputs")
    publish(files, a.destination, a.version)
