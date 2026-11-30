"""Independently audit all saved hard momenta in the fiducial fixed-order survey."""

import argparse
import json
import math
from pathlib import Path


def mass(vectors):
    e, px, py, pz = (sum(x[j] for x in vectors) for j in range(4))
    return math.sqrt(max(0.0, e * e - px * px - py * py - pz * pz))


def check(base):
    out = {}
    for flavour in ("mixed", "4e"):
        n = 0
        bounds = [math.inf, -math.inf]
        channels = 0
        for file in sorted((base / flavour / "SubProcesses").glob("P*/G*/events.lhe")):
            if not (file.parent / "audit.json").is_file():
                continue
            channels += 1
            with file.open() as src:
                for line in src:
                    if line.strip() != "<event>":
                        continue
                    size = int(next(src).split()[0])
                    particles = [next(src).split() for _ in range(size)]
                    leptons = [
                        r
                        for r in particles
                        if r[1] == "1" and abs(int(r[0])) in (11, 13)
                    ]
                    if len(leptons) != 4:
                        raise ValueError("Expected four final hard leptons")
                    pdgs = [int(r[0]) for r in leptons]
                    p = [tuple(float(r[j]) for j in (9, 6, 7, 8)) for r in leptons]
                    pt = [math.hypot(row[1], row[2]) for row in p]
                    eta = [math.asinh(row[3] / t) for row, t in zip(p, pt)]
                    m = mass(p)
                    pairs = []
                    for a, b, c, d in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)):
                        if pdgs[a] == -pdgs[b] and pdgs[c] == -pdgs[d]:
                            pairs.append(
                                sorted((mass((p[a], p[b])), mass((p[c], p[d]))))
                            )
                    if (
                        min(pt) < 6 - 1e-7
                        or max(map(abs, eta)) > 3 + 1e-7
                        or not 116 - 1e-6 <= m <= 134 + 1e-6
                        or not any(
                            lo >= 6 - 1e-6 and 60 - 1e-6 <= hi <= 110 + 1e-6
                            for lo, hi in pairs
                        )
                    ):
                        raise ValueError(
                            f"Fiducial input mismatch {file} m4l={m} pt={pt} eta={eta} masses={pairs}"
                        )
                    n += 1
                    bounds = [min(bounds[0], m), max(bounds[1], m)]
        if not n:
            raise ValueError(f"No hard events saved for {flavour}")
        out[flavour] = dict(
            checked_hard_events=n,
            channels_with_event_files=channels,
            min_mass_gev=bounds[0],
            max_mass_gev=bounds[1],
        )
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    a.output.write_text(json.dumps(check(a.work), indent=2, allow_nan=False) + "\n")
