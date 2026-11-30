"""Expose MadGraph's helicity-summed leading-colour flows for showering EW reweighted events."""

import argparse
from pathlib import Path
import re
import shutil
import subprocess
import sys


def build(source, output, jobs):
    shutil.copytree(
        source,
        output,
        symlinks=True,
        ignore=shutil.ignore_patterns("*.o", "*.dylib", "*.so", "*.a", "*.ps"),
    )
    directory = output / "SubProcesses"
    files = sorted(directory.glob("P*/matrix.f"))
    if not files:
        raise ValueError("Missing target squared amplitudes")
    for f in files:
        s = f.read_text()
        labels = re.findall(
            r"(?m)^C\s+[+-]?\d+\s+T\((\d+),(\d+)\)\s+T\((\d+),(\d+)\)", s
        )
        if len(labels) not in (1, 2):
            raise ValueError(f"Unexpected colour basis in {f}")
        # Four massless external quarks, each with one colour/anticolour endpoint.
        if any(set(map(int, g)) != {1, 2, 7, 8} for g in labels):
            raise ValueError(f"Invalid colour contractions in {f}")
        find = "      REAL*8 CF(NCOLOR,NCOLOR)"
        if s.count(find) != 1:
            raise ValueError("Unexpected matrix file declarations")
        s = s.replace(
            find,
            find
            + "\n      REAL*8 SSC_COL(2)\n      INTEGER SSC_LEGS(4,2)\n      COMMON /SSC_EW_FLOW/ SSC_COL,SSC_LEGS",
        )
        pattern = r"(?m)^(      M\d+_MATRIX = 0.D0)\s*$"
        code = []
        for i, g in enumerate(labels, 1):
            code += [f"      SSC_LEGS({k},{i})={q}" for k, q in enumerate(g, 1)]
            code += [
                f"      SSC_COL({i})=SSC_COL({i})+CF({i},{i})",
                f"     &      *DBLE(JAMP({i})*DCONJG(JAMP({i})))",
            ]
        s, n = re.subn(pattern, lambda m: m[1] + "\n" + "\n".join(code), s)
        if n != 1:
            raise ValueError("Missing target matrix evaluation")
        f.write_text(s)
    extension = "dylib" if sys.platform == "darwin" else "so"
    subprocess.run(
        ["make", "-j", str(jobs), "liball_2me." + extension], cwd=directory, check=True
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--jobs", type=int, default=5)
    a = p.parse_args()
    build(a.source.resolve(), a.output.resolve(), a.jobs)
