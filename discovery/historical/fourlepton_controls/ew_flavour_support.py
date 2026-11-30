"""Audit every external light-quark flavour class in the generated proposal and target."""

import argparse
import hashlib
import json
from pathlib import Path
import re


def extract(file, leptons):
    lines = re.findall(
        r"DATA \(IDUP\(I,\d+,\d+\),I=1,\s*8\)/([^/]+)/", file.read_text(), re.I
    )
    if not lines:
        raise ValueError("No eight-leg external process rows")
    signatures = set()
    for line in lines:
        p = list(map(int, line.split(",")))
        if p[2:6] != leptons or any(abs(i) not in (1, 2, 3, 4) for i in p[:2] + p[-2:]):
            raise ValueError("Unexpected external state")
        # The identical proton beams and unordered jet observables give these symmetries.
        signatures.add(tuple(sorted(p[:2]) + sorted(p[-2:])))
    return signatures


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "target", type=Path, help="Path containing target-mixed.inc and target-4e.inc"
    )
    p.add_argument(
        "proposal",
        type=Path,
        help="Proposal root with flavour/process/SubProcesses directories",
    )
    p.add_argument("output", type=Path)
    a = p.parse_args()
    result = {}
    for f, leptons in (("mixed", [-11, 11, -13, 13]), ("4e", [-11, 11, -11, 11])):
        target = a.target / f"target-{f}.inc"
        (source,) = (a.proposal / f).glob("process/SubProcesses/P*/leshouche.inc")
        ref = extract(target, leptons)
        seen = extract(source, leptons)
        if not seen == ref:
            raise ValueError(f"Missing {sorted(ref-seen)} and extra {sorted(seen-ref)}")
        result[f] = dict(
            all_signatures=sorted(ref),
            classes=len(ref),
            target_sha256=hashlib.sha256(target.read_bytes()).hexdigest(),
            proposal_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        )
    a.output.write_text(json.dumps(result, separators=(",", ":")) + "\n")
