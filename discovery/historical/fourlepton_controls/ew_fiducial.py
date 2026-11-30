"""Integrate the complete LO electroweak amplitudes in a loose truth-level mass window.

Each MG survey channel integrates a partition of the complete matrix element. Sampling
a uniformly random fixed subset in each stratum gives a design-based early estimate.
The finished survey sums every positive symfact entry, as MG5's sum_html does.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import random
import re
import shlex
import statistics
import subprocess

FLAVOURS = {"mixed": [-11, 11, -13, 13], "4e": [-11, 11, -11, 11]}


def prepare(source, target, flavour, cutfile, seed):
    sub = source / "SubProcesses"
    (pdir,) = [q for q in sub.glob("P*") if q.is_dir()]
    dest = target / "SubProcesses" / pdir.name
    dest.mkdir(parents=True, exist_ok=True)
    if (dest / "madevent").is_file():
        return dest
    for folder, output, skip in [
        (source, target, {"SubProcesses", "Events", "HTML", "RunWeb"}),
        (sub, dest.parent, {pdir.name, "randinit", "dummy_fct.f"}),
        (pdir, dest, {"madevent", "dummy_fct.o", "dummy_fct.f", "Hel"}),
    ]:
        for child in folder.iterdir():
            if child.name in skip or child.name.startswith("G") and child.is_dir():
                continue
            out = output / child.name
            if not out.exists() and not out.is_symlink():
                out.symlink_to(child.resolve(), target_is_directory=child.is_dir())
    pdgs = re.findall(
        r"DATA \(IDUP\(I,1,\d+\),I=1,8\)/([^/]+)/",
        (pdir / "leshouche.inc").read_text(),
        re.I,
    )
    if not pdgs or any(
        list(map(int, row.split(",")))[2:6] != FLAVOURS[flavour] for row in pdgs
    ):
        raise ValueError("External leg layout mismatch")
    hook = cutfile.read_text().replace(
        "NUM_PAIRINGS", "1" if flavour == "mixed" else "2"
    )
    old = (pdir / "dummy_fct.f").read_text()
    if old.count("      dummy_cuts=.true.") != 1:
        raise ValueError("Unexpected MadGraph custom-cut hook")
    (dest / "dummy_fct.f").write_text(old.replace("      dummy_cuts=.true.", hook))
    (dest.parent / "randinit").write_text(f"r={seed}\n")
    subprocess.run(
        ["make", "dummy_fct.o"], cwd=dest, check=True, stdout=subprocess.DEVNULL
    )
    todo = subprocess.check_output(["make", "-n", "madevent"], cwd=dest, text=True)
    link = [shlex.split(line) for line in todo.splitlines() if " -o madevent " in line]
    if len(link) != 1:
        raise ValueError("Expected one linker command")
    subprocess.run(link[0], cwd=dest, check=True)
    return dest


def plan(pdir, seed, nstrata):
    channels = [
        (i, int(m))
        for row in (pdir / "symfact.dat").read_text().splitlines()
        if len(row.split()) == 2
        for i, m in [row.split()]
        if int(m) > 0
    ]
    if len(set(i for i, _ in channels)) != len(channels):
        raise ValueError("Duplicate configuration")
    # Adjacent positive diagram configurations share similar kinematics.
    rng = random.Random(seed)
    strata = []
    for n in range(nstrata):
        sub = channels[
            len(channels) * n // nstrata : len(channels) * (n + 1) // nstrata
        ]
        rng.shuffle(sub)
        strata.append(sub)
    return strata


def integrate(task, points):
    flavour, pdir, channel, factor = task
    dest = pdir / f"G{channel}"
    dest.mkdir(exist_ok=True)
    rec = dest / "audit.json"
    if rec.exists():
        return
    input_text = f"{points} 3 3\n0.3\n2\n1\n1\n{channel}\n"
    (dest / "input_app.txt").write_text(input_text)
    with (dest / "driver.log").open("w") as out:
        subprocess.run(
            [str(pdir / "madevent")],
            cwd=dest,
            input=input_text,
            text=True,
            stdout=out,
            stderr=subprocess.STDOUT,
            check=True,
        )
    rows = (dest / "results.dat").read_text().splitlines()
    first = rows[0].split()
    if len(first) < 10:
        raise ValueError(f"Invalid integration for {flavour} {channel}")
    cross = float(first[9]) * factor * 1000
    err = math.hypot(float(first[1]), float(first[2])) * factor * 1000
    rec.write_text(
        json.dumps(
            dict(
                channel=channel,
                factor=factor,
                cross_section_fb=cross,
                integration_se_fb=err,
                points=int(first[3]),
            )
        )
        + "\n"
    )
    # These per-channel temporary VEGAS grids are unnecessary for this rate-only calculation.
    for name in ("ftn25", "ftn26", "ftn99", "driver.log"):
        path = dest / name
        if path.is_file():
            path.unlink()


def estimate(pdir, strata, max_rank):
    total, designvar, mcvar = 0.0, 0.0, 0.0
    counts = []
    for group in strata:
        N = len(group)
        use = min(N, max_rank)
        raw = [
            json.loads((pdir / f"G{i}/audit.json").read_text()) for i, m in group[:use]
        ]
        vals = [r["cross_section_fb"] for r in raw]
        stat = sum(r["integration_se_fb"] ** 2 for r in raw)
        # Sample variance includes integration noise. Separate terms avoid counting it twice.
        if use < 2:
            raise ValueError("Two completed channels per stratum required")
        designvar += (
            N**2
            * (1 - use / N)
            * max(0.0, statistics.variance(vals) - stat / use)
            / use
        )
        mcvar += N**2 * stat / use**2
        total += N * statistics.mean(vals)
        counts.append([use, N])
    return dict(
        cross_section_fb=total,
        design_se_fb=math.sqrt(designvar),
        integration_se_fb=math.sqrt(mcvar),
        sampled_channels=sum(n for n, _ in counts),
        all_channels=sum(n for _, n in counts),
        strata_counts=counts,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("exported", "target"):
        p.add_argument(name, type=Path)
    p.add_argument("--jobs", type=int, default=12)
    p.add_argument("--points", type=int, default=180)
    p.add_argument("--seed", type=int, default=937019)
    p.add_argument(
        "--selection-seed",
        type=int,
        default=937019,
        help="Keep fixed to compare integration seeds on the same diagrams",
    )
    p.add_argument("--strata", type=int, default=16)
    p.add_argument("--ranks", type=int, nargs="+", default=[2, 5, 12, 60])
    a = p.parse_args()
    pdirs = {}
    cfg = {}
    for i, flavour in enumerate(FLAVOURS):
        pdirs[flavour] = prepare(
            a.exported.resolve() / ("ew4ljj_" + flavour) / "process",
            a.target.resolve() / flavour,
            flavour,
            Path(__file__).with_suffix(".f"),
            a.seed + i,
        )
        cfg[flavour] = plan(pdirs[flavour], a.selection_seed + 983 * i, a.strata)
    previous = 0
    for limit in a.ranks:
        tasks = [
            (f, pdirs[f], ch, m)
            for j in range(previous, limit)
            for k in range(a.strata)
            for f in FLAVOURS
            for ch, m in cfg[f][k][j : j + 1]
        ]
        with ThreadPoolExecutor(a.jobs) as pool:
            list(pool.map(lambda t: integrate(t, a.points), tasks))
        result = {f: estimate(pdirs[f], cfg[f], limit) for f in FLAVOURS}
        result.update(
            note="Loose parton-level 116-134 GeV m4l, pTl>6 GeV, generator |eta_l|<3, larger OSSF 60-110 GeV, smaller >6 GeV; no isolation, ID or detector smearing. The massless SM hard 4mu equals 4e. The two same-flavour rates share their numerical error.",
            pdf="nn23lo1",
            sqrt_s_gev=40000,
            seed=a.seed,
            selection_seed=a.selection_seed,
            points=a.points,
            rank=limit,
        )
        result["sum_fb"] = (
            result["mixed"]["cross_section_fb"] + 2 * result["4e"]["cross_section_fb"]
        )
        for k in ("design_se_fb", "integration_se_fb"):
            result["sum_" + k] = math.hypot(result["mixed"][k], 2 * result["4e"][k])
        (a.target / f"stage-{limit}.json").write_text(
            json.dumps(result, indent=2, allow_nan=False) + "\n"
        )
        print(
            limit,
            result["sum_fb"],
            result["sum_design_se_fb"],
            result["sum_integration_se_fb"],
            flush=True,
        )
        previous = limit


if __name__ == "__main__":
    main()
