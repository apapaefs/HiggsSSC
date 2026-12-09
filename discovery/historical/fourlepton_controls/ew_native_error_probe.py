"""Repeat two integrations with anomalous MadEvent iteration-compatibility errors."""

import argparse
import json
import math
import statistics
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from ew_native_campaign import generate, setup
from ew_native_release import events, ew_event
from ew_native_storage import activate_writer


def mass(vectors):
    p = [math.fsum(x) for x in zip(*vectors)]
    return math.sqrt(max(0, p[3] ** 2 - sum(v**2 for v in p[:3])))


def loose(body, n, m):
    leptons = [
        p for r in body[:n] if (p := r.split())[1] == "1" and abs(int(p[0])) in (11, 13)
    ]
    if not 116 <= m <= 134:
        return False
    vectors = [tuple(map(float, p[6:10])) for p in leptons]
    for px, py, pz, _ in vectors:
        pt = math.hypot(px, py)
        if pt < 6 or abs(math.asinh(pz / pt)) >= 3:
            return False
    plus = [v for v, p in zip(vectors, leptons) if int(p[0]) > 0]
    minus = [v for v, p in zip(vectors, leptons) if int(p[0]) < 0]
    for pair in (minus, minus[::-1]):
        low, high = sorted(mass([a, b]) for a, b in zip(plus, pair))
        if low > 6 and 60 < high < 110:
            return True
    return False


def inspect(directory, flavour):
    fields = (directory / "results.dat").read_text().splitlines()
    row = fields[0].split()
    out = {
        "xsec_fb": 1000 * float(row[9]),
        "native_se_fb": 1000 * float(row[1]),
        "calls": int(row[3]),
        "iterations": int(row[5]),
        "native_rows": fields[1:4],
    }
    path = directory / "events.lhe.gz"
    if path.exists():
        points = []
        for h, body in events(path):
            m, _ = ew_event(body, int(h[0]), flavour)
            points.append((m, float(h[2]), loose(body, int(h[0]), m)))
        sumw = sum(w for _, w, _ in points)
        out.update(
            events=len(points),
            mass_range_GeV=[min(m for m, _, _ in points), max(m for m, _, _ in points)]
            if points
            else [],
            loose_116_134_events=sum(yes for _, _, yes in points),
            loose_116_134_fb=out["xsec_fb"]
            * sum(w for _, w, yes in points if yes)
            / sumw
            if sumw
            else 0,
            m110_160_events=sum(110 <= m <= 160 for m, _, _ in points),
            m124_126_events=sum(124 <= m <= 126 for m, _, _ in points),
        )
        if len(points) <= 5:
            out["individual_truth_masses_GeV"] = [m for m, _, _ in points]
    log = directory / "native.log"
    if log.exists():
        text = log.read_text().rsplit("Results Last", 1)[-1]
        out["last_iterations_native_log"] = text[
            : text.find("-------", text.find("Chi**2"))
        ].strip()
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Original ew-parallel directory")
    parser.add_argument("campaign", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument(
        "--reference",
        type=Path,
        help="Archived baseline.json for the two earlier pilot grids and original native runs",
    )
    args = parser.parse_args()
    root = args.campaign.resolve()
    probe = root / "error-probe"
    probe.mkdir(exist_ok=True)
    baseline = json.loads(args.reference.read_text()) if args.reference else {}
    jobs = []
    for n, (f, chart) in enumerate((("4e", "1985"), ("4mu", "1001.007"))):
        src, pdir = setup(
            args.source.resolve() / ("ew4ljj_" + f) / "process", probe / f
        )
        activate_writer(
            pdir, (root / f / "SubProcesses" / pdir.name / "madevent").resolve()
        )
        for species in () if args.reference else ("4e", "4mu"):
            for run in ("ew-parallel", "samples"):
                source = (
                    args.source.resolve().parent
                    / run
                    / ("ew4ljj_" + species)
                    / "process/SubProcesses"
                    / pdir.name
                )
                directory = source / ("G" + chart)
                baseline[f"{run}/{species}/G{chart}"] = inspect(directory, species)
            directory = (
                root / species / "SubProcesses" / pdir.name / ("G" + chart + "-r0")
            )
            baseline[f"native/{species}/G{chart}"] = inspect(directory, species)
        for replica in range(4):
            jobs.append(
                {
                    "flavour": f,
                    "chart": chart,
                    "factor": 1,
                    "pilot_pb": baseline[f"ew-parallel/{f}/G{chart}"]["xsec_fb"] / 1000,
                    "copies": 4,
                    "replica": replica,
                    "points": 3200,
                    "seed": 680011 + n + replica * 2,
                    "source": str(src),
                    "pdir": str(pdir),
                }
            )
    jobs.sort(key=lambda j: j["seed"])
    (probe / "plan.json").write_text(json.dumps(jobs, indent=2) + "\n")
    (probe / "baseline.json").write_text(json.dumps(baseline, indent=2) + "\n")
    with ThreadPoolExecutor(max_workers=args.workers) as executor:
        list(executor.map(generate, jobs))
    results = {}
    for job in jobs:
        directory = Path(job["pdir"]) / f"G{job['chart']}-r{job['replica']}"
        results[str(job["seed"])] = inspect(directory, job["flavour"])
    summary = {}
    for f in ("4e", "4mu"):
        rows = [results[str(j["seed"])] for j in jobs if j["flavour"] == f]
        summary[f] = {
            k: {
                "equal_mean": statistics.mean(r[k] for r in rows),
                "between_seed_se": statistics.stdev(r[k] for r in rows)
                / math.sqrt(len(rows)),
            }
            for k in ("xsec_fb", "loose_116_134_fb")
        }
        summary[f]["native_quadrature_se_fb"] = math.sqrt(
            sum(r["native_se_fb"] ** 2 for r in rows)
        ) / len(rows)
    (probe / "summary.json").write_text(
        json.dumps(
            {"baseline": baseline, "new_seeds": results, "summary": summary}, indent=2
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
