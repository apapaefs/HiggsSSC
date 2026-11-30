"""Apply the published SDC lepton cuts to the signed qq/gg→4l hard events."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
import json
import math
from pathlib import Path
import re

from sdc import last_stage

MASSES = (120, 130, 140)
RESPONSE_SCALE = (0.8, 1.0, 1.2)


def estimate(sample):
    path = Path(sample["input_lhe"])
    # SDC quotes 0.8 and 1.9 GeV resolutions at 140 for 4mu and calorimeter 4e,
    # plus 0.5 GeV calorimeter pileup/shower smearing in quadrature. Approximate
    # the combined width by the RMS for the 1:2:1 flavour mixture.
    resolution140 = math.sqrt((0.8**2 + 1.9**2 + 0.5**2) / 2.0)
    sums = {(m, s): [0.0, 0.0, 0.0] for m in MASSES for s in RESPONSE_SCALE}
    sumw = sumw2 = 0.0
    count = 0
    with gzip.open(path, "rt") as f:
        for line in f:
            if not re.match(r"\s*<event(?:\s|>)", line):
                continue
            head = next(f).split()
            n = int(head[0])
            w = float(head[2])
            lep = []
            for _ in range(n):
                col = next(f).split()
                pid = int(col[0])
                status = int(col[1])
                if status == 1 and abs(pid) in (11, 13):
                    lep.append((pid, *map(float, col[6:10])))
            if len(lep) != 4 or not math.isfinite(w):
                raise ValueError("Expected direct four-lepton hard event")
            sumw += w
            sumw2 += w * w
            count += 1
            if last_stage(lep) != 3:
                continue
            px, py, pz, e = map(sum, zip(*(p[1:5] for p in lep)))
            truth = math.sqrt(max(0.0, e**2 - px**2 - py**2 - pz**2))
            for (mass, relative), acc in sums.items():
                width = mass / 140 * resolution140 * relative
                lo = (mass - 2 * width - truth) / (width * math.sqrt(2))
                hi = (mass + 2 * width - truth) / (width * math.sqrt(2))
                q = 0.78 * 0.85**3 * 0.95 * (math.erf(hi) - math.erf(lo)) / 2
                acc[0] += w * q
                acc[1] += w * w * q
                acc[2] += w * w * q * q
    if count != sample["normalization"]["denominator_event_count"] or sumw <= 0:
        raise ValueError("LHE count or denominator mismatch")
    out = []
    rate = sample["normalization"]["target_cross_section_pb"] * 1000 * 10
    for (m, s), (wy, w2y, w2y2) in sums.items():
        q = wy / sumw
        error = math.sqrt(max(0.0, w2y2 - 2 * q * w2y + q * q * sumw2)) / sumw
        out.append(
            {
                "mass_gev": m,
                "resolution_scale": s,
                "expected_events": rate * q,
                "mc_error_events": rate * error,
            }
        )
    return {
        "sample": sample["name"],
        "hard_events": count,
        "lhe_sha256_from_archive": sample["input_lhe_sha256"],
        "selected_at_10fb": out,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive_manifest", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--jobs", type=int, default=3)
    a = p.parse_args()
    m = json.loads(a.archive_manifest.read_text())
    samples = [s for s in m["samples"] if s["category"] == "irreducible"]
    if len(samples) != 6 or m["collider"]["sqrt_s_tev"] != 40:
        raise ValueError("Expected the six 40 TeV continuum inputs")
    with ProcessPoolExecutor(max_workers=a.jobs) as pool:
        result = list(pool.map(estimate, samples))
    a.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
