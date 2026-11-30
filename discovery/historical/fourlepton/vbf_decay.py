"""Evaluate SDC acceptance for independent VBF Higgs momenta with scalar H→4l decays."""

import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path
import xml.etree.ElementTree as ET
from sdc import last_stage

# SM H→4l (l=e,mu), CERN Report 2011-002 4-fermion tables.
BR4L = {120: 7.66e-5, 130: 1.88e-4, 140: 3.21e-4, 160: 1.91e-4}


def records(path):
    with gzip.open(path, "rb") as f:
        for _, node in ET.iterparse(f, events=("end",)):
            if node.tag == "init":
                lines = node.text.strip().splitlines()
                n = int(lines[0].split()[9])
                cross = [r.split() for r in lines[1 : 1 + n]]
                yield sum(float(r[0]) for r in cross), math.sqrt(
                    sum(float(r[1]) ** 2 for r in cross)
                )
            if node.tag != "event":
                continue
            lines = node.text.strip().splitlines()
            head = lines[0].split()
            count = int(head[0])
            final = []
            for line in lines[1 : 1 + count]:
                a = line.split()
                pid = int(a[0])
                status = int(a[1])
                if status == 1 and abs(pid) in (11, 13, 25):
                    final.append((pid, *map(float, a[6:10])))
            yield float(head[2]), final
            node.clear()


def boost(p, beta):
    b2 = sum(b * b for b in beta)
    gamma = 1 / math.sqrt(1 - b2)
    dot = sum(x * b for x, b in zip(p[1:4], beta))
    energy = p[4]
    factor = gamma * energy + (gamma * gamma / (gamma + 1)) * dot
    return (
        p[0],
        *(x + factor * b for x, b in zip(p[1:4], beta)),
        gamma * (energy + dot),
    )


def calculate(ggfile, vbfile, mass):
    vbf = records(vbfile)
    gg = records(ggfile)
    cross, err = next(vbf)
    next(gg)
    den = den2 = 0.0
    sums = [0.0] * 4
    sum2 = [0.0] * 4
    count = 0
    for wv, parent in vbf:
        wg, decay = next(gg)
        if (
            len(parent) != 1
            or parent[0][0] != 25
            or len(decay) != 4
            or min(wg, wv) <= 0
        ):
            raise ValueError("Malformed hard event")
        p = parent[0]
        total = list(map(sum, zip(*(l[1:] for l in decay))))
        reverse = [-x / total[3] for x in total[:3]]
        forward = [x / p[4] for x in p[1:4]]
        lep = [boost(boost(l, reverse), forward) for l in decay]
        w = wg * wv
        den += w
        den2 += w * w
        count += 1
        for i in range(last_stage(lep) + 1):
            sums[i] += w
            sum2[i] += w * w
    eff = sums[-1] / den
    error = math.sqrt(sum2[-1] * (1 - eff) ** 2 + (den2 - sum2[-1]) * eff**2) / den
    sdc = 0.78 * 0.85**3 * 0.95 * math.erf(2 / math.sqrt(2))
    coeff = 10000 * BR4L[mass] * sdc
    return {
        "mass_gev": mass,
        "events": count,
        "br_4l": BR4L[mass],
        "vbf_lo_pb": cross,
        "vbf_integration_error_pb": err,
        "ggf_decay_lhe_sha256": hashlib.sha256(ggfile.read_bytes()).hexdigest(),
        "vbf_lhe_sha256": hashlib.sha256(vbfile.read_bytes()).hexdigest(),
        "fiducial_acceptance": sums[2] / den,
        "pair_selection_acceptance": eff,
        "pair_selection_mc_se": error,
        "sdc_vbf_signal_events_10fb": coeff * cross * eff,
        "sdc_vbf_signal_mc_error": coeff * math.hypot(cross * error, err * eff),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("gg_events", type=Path)
    p.add_argument("vbf_events", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()

    def lhe(base, m):
        return base / f"m{m}" / "unweighted_events.lhe.gz"

    result = [
        calculate(lhe(a.gg_events, m), lhe(a.vbf_events, m), m) for m in sorted(BR4L)
    ]
    a.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
