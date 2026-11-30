"""Evaluate SDC's low-mass hard-lepton acceptance and parametrized signal yield."""

import argparse
import gzip
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path
import xml.etree.ElementTree as ET

# LHC Higgs Cross Section Working Group, CERN Report 2011-002, total widths [GeV].
WIDTH = {
    110: 0.00282,
    150: 0.0173,
    120: 0.00347,
    125: 0.00403,
    130: 0.00487,
    140: 0.00812,
    160: 0.0829,
}
STAGES = ("all", "two_trigger_leptons", "four_fiducial_leptons", "dilepton_windows")


def pair_mass(a, b):
    px, py, pz, e = [x + y for x, y in zip(a[1:5], b[1:5])]
    return math.sqrt(max(0.0, e * e - px * px - py * py - pz * pz))


def last_stage(leptons):
    def pt(p):
        return math.hypot(p[1], p[2])

    fid = sorted(
        (p for p in leptons if pt(p) > 10 and abs(math.asinh(p[3] / pt(p))) < 2.5),
        key=pt,
        reverse=True,
    )
    if len(fid) < 2 or pt(fid[1]) <= 20:
        return 0
    if len(fid) < 4:
        return 1
    # SDC considers only the four highest-pT accepted leptons and first picks the Z.
    quad = fid[:4]
    pairs = [
        (abs(pair_mass(quad[i], quad[j]) - 91.1876), i, j)
        for i, j in combinations(range(4), 2)
        if quad[i][0] == -quad[j][0]
    ]
    if not pairs:
        return 2
    distance, i, j = min(pairs)
    a, b = [p for k, p in enumerate(quad) if k not in (i, j)]
    return 3 if distance <= 10 and a[0] == -b[0] and pair_mass(a, b) > 20 else 2


def scan(path, mass):
    sums = [0.0] * 4
    sum2 = [0.0] * 4
    flavours = {"4e": 0, "4mu": 0, "2e2mu": 0}
    n = 0
    with gzip.open(path, "rb") as f:
        for _, el in ET.iterparse(f, events=("end",)):
            if el.tag == "init":
                body = el.text.strip().splitlines()
                nproc = int(body[0].split()[9])
                process_rows = [line.split() for line in body[1 : 1 + nproc]]
                cross_pb = sum(float(row[0]) for row in process_rows)
                cross_err_pb = math.sqrt(
                    sum(float(row[1]) ** 2 for row in process_rows)
                )
            if el.tag != "event":
                continue
            rows = el.text.strip().splitlines()
            record = rows[0].split()
            count = int(record[0])
            w = float(record[2])
            lep = []
            for line in rows[1 : 1 + count]:
                col = line.split()
                pid = int(col[0])
                status = int(col[1])
                if status == 1 and abs(pid) in (11, 13):
                    lep.append((pid, *map(float, col[6:10])))
            if len(lep) != 4 or w <= 0:
                raise ValueError("Expected positive-weight direct ggF→4l signal")
            n += 1
            flavours[
                {0: "4mu", 2: "2e2mu", 4: "4e"}[sum(abs(p[0]) == 11 for p in lep)]
            ] += 1
            for i in range(last_stage(lep) + 1):
                sums[i] += w
                sum2[i] += w * w
            el.clear()
    if not n or any(v <= 0 for v in flavours.values()):
        raise ValueError("Incomplete flavour content")
    efficiencies = {}
    for i, stage in enumerate(STAGES):
        e = sums[i] / sums[0]
        err = math.sqrt(sum2[i] * (1 - e) ** 2 + (sum2[0] - sum2[i]) * e**2) / sums[0]
        efficiencies[stage] = {"value": e, "mc_error": err}
    # The generated pole width is common to the shape samples. Resonant integrated cross sections scale as 1/Gamma.
    scale_fb = 1000 * 0.004 / WIDTH[mass]
    probability = 0.78 * 0.85**3 * 0.95 * math.erf(2 / math.sqrt(2))
    yield10 = (
        10
        * cross_pb
        * scale_fb
        * efficiencies["dilepton_windows"]["value"]
        * probability
    )
    stat = (
        10
        * scale_fb
        * probability
        * math.hypot(
            cross_pb * efficiencies["dilepton_windows"]["mc_error"],
            cross_err_pb * efficiencies["dilepton_windows"]["value"],
        )
    )
    return {
        "mass_gev": mass,
        "events": n,
        "flavours": flavours,
        "lhe_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "efficiencies": efficiencies,
        "generated_xsec_pb": cross_pb,
        "generated_xsec_error_pb": cross_err_pb,
        "width_corrected_born_ggf_4l_fb": cross_pb * scale_fb,
        "sdc_prompt_efficiency_and_window": probability,
        "sdc_ggf_signal_events_10fb": yield10,
        "sdc_ggf_signal_mc_error": stat,
        "sdc_historical_signal_events_10fb": {120: 18 / 5, 130: 18}.get(mass),
        "sdc_historical_background_events_10fb": {120: 3.5 / 2, 130: 3.5}.get(mass),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "events", type=Path, help="ggH4l/Events in the historical generator output"
    )
    p.add_argument("output", type=Path)
    p.add_argument("--masses", type=int, nargs="+", default=sorted(WIDTH))
    a = p.parse_args()
    result = [
        scan(a.events / f"m{m}" / "unweighted_events.lhe.gz", m)
        for m in sorted(a.masses)
    ]
    a.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
