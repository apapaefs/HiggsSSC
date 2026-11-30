"""Replay independent heavy-flavour control shards with the GEM cuts and pool their exposures."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess

PROCESSES = ("bkg_zbb_ee", "bkg_zbb_mumu", "bkg_ttbar")
WINDOWS = ((120, 130), (110, 160), (100, 170))


def replay(shard, exe, work):
    name = shard.parent.name
    paths = list((shard / "provenance").glob("*-manifest_ssc.json"))
    if len(paths) != 1:
        raise ValueError(f"Ambiguous manifest in {shard}")
    data = paths[0].read_bytes()
    if not paths[0].name.startswith(hashlib.sha256(data).hexdigest()):
        raise ValueError("Manifest digest mismatch")
    m = json.loads(data)
    s = m["samples"][0]
    p = m["reducible_control_partition"]
    norm = s["normalization"]
    src = shard / "raw/events" / name / "herwig/events" / (name + ".root")
    root = s["shower_completion"]["artifacts"]["roots"][0]
    if (
        s["name"] != name
        or s["decay_bias"]["enabled"]
        or s["status"] != "complete"
        or p["events"] != norm["denominator_event_count"]
        or src.stat().st_size != root["size"]
    ):
        raise ValueError(f"Unexpected control properties: {shard}")
    file = work / (name + "_" + shard.name + ".csv")
    idx = list((shard / "raw/analysis/ssc" / name).glob("*.root"))
    if (
        s["selection_profile"] != "ssc"
        or m["detector_profile"] != "ssc"
        or len(idx) != 1
    ):
        raise ValueError("Unexpected source index profile")
    run = subprocess.run(
        [str(exe), str(src), str(s["seeds"]["analysis"]), str(file), str(idx[0])],
        capture_output=True,
        text=True,
        check=True,
    )
    audit = json.loads(run.stdout)
    entries = audit["entries"]
    w = audit["sumw"] / entries
    if (
        w <= 0
        or not math.isclose(audit["sumw2"] / entries, w * w, rel_tol=1e-8)
        or s["weight_sums"]["generated_raw"]["entries"] != entries
    ):
        raise ValueError(
            f"Constant, positive saved event weights required for count bound: {shard}"
        )
    if not math.isclose(norm["denominator_sumw"], p["events"]):
        raise ValueError("Expected unit hard weights")
    sigma = 1000 * norm["target_cross_section_pb"] * w
    selected = defaultdict(lambda: defaultdict(float))
    any_counts = Counter()
    with file.open() as f:
        for e in csv.DictReader(f):
            mid = float(e["mass_gev"])
            source = int(e["source"])
            pr = float(e["response_probability"])
            for win in WINDOWS:
                if win[0] <= mid < win[1]:
                    selected[win][source] += pr
    return (
        name,
        p["start"],
        p["stop"],
        p["source_sha256"],
        entries,
        sigma,
        {
            win: (
                len(selected[win]),
                sum(selected[win].values()),
                sum(v * v for v in selected[win].values()),
            )
            for win in WINDOWS
        },
    )


def poisson_upper(k):
    def cdf(mu):
        return math.exp(-mu) * sum(mu**j / math.factorial(j) for j in range(k + 1))

    low, high = 0.0, max(10.0, 2.0 * (k + 1))
    while cdf(high) > 0.05:
        high *= 2
    for _ in range(65):
        mid = (low + high) / 2
        if cdf(mid) > 0.05:
            low = mid
        else:
            high = mid
    return high


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("controls", type=Path)
    p.add_argument("executable", type=Path)
    p.add_argument("scratch", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--jobs", type=int, default=6)
    a = p.parse_args()
    shards = sorted(
        d for n in PROCESSES for d in (a.controls / n).glob("[0-9]*") if d.is_dir()
    )
    a.scratch.mkdir(parents=True, exist_ok=True)
    exe = a.executable.resolve()
    with ThreadPoolExecutor(max_workers=a.jobs) as pool:
        rows = list(pool.map(lambda d: replay(d, exe, a.scratch), shards))
    result = {}
    maxima = []
    counts = Counter()
    for proc in PROCESSES:
        group = sorted(r for r in rows if r[0] == proc)
        if (
            len(group) != 100
            or group[0][1] != 0
            or group[-1][2] != 1000000
            or any(a[2] != b[1] for a, b in zip(group, group[1:]))
            or len({r[3] for r in group}) != 1
        ):
            raise ValueError(f"Incomplete or overlapping shards for {proc}")
        details = {}
        n = group[-1][2]
        maxima.append(max(r[5] for r in group) / n)
        for win in WINDOWS:
            raw = sum(r[6][win][0] for r in group)
            counts[win] += raw
            details[str(win)] = {
                "candidate_sources": raw,
                "selected_fb": sum(r[5] * r[6][win][1] for r in group) / n,
                "source_mc_se_fb": math.sqrt(
                    sum(r[5] ** 2 * r[6][win][2] for r in group)
                )
                / n,
            }
        result[proc] = {
            "parent_lhe_sha256": group[0][3],
            "generated": n,
            "saved": sum(r[4] for r in group),
            "effective_cross_section_fb_range": [
                min(r[5] for r in group),
                max(r[5] for r in group),
            ],
            "windows_gev": details,
        }
    output = {
        "processes": result,
        "joint_95_upper_fb": {
            str(win): poisson_upper(counts[win]) * max(maxima) for win in WINDOWS
        },
        "bound": "One-sided Poisson on any possible accepted source, largest per-event rate over processes. Failed showers have zero response.",
    }
    a.output.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")
