"""Run the native MadEvent survey on every continuum chart, preserving its event stream.

The pilot rates set the numerical work allocation only. Every positive symmetry entry
is included, including entries for which the pilot happened to return zero. Replicas
of a given chart have equal integration budgets. Their estimates can be averaged
before summing the charts, just as for independently seeded integrations.
"""

import argparse
import fcntl
import gzip
import json
import math
import shutil
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path


def setup(source, dest):
    src_sub = source / "SubProcesses"
    (name,) = (src_sub / "subproc.mg").read_text().split()
    proc = src_sub / name
    run = dest / "SubProcesses" / name
    run.mkdir(parents=True, exist_ok=True)
    for left, right, omit in [
        (source, dest, {"SubProcesses", "Events", "HTML", "RunWeb"}),
        (src_sub, run.parent, {name, "randinit"}),
        (proc, run, {"madevent"}),
    ]:
        for item in left.iterdir():
            if item.name in omit or item.is_dir() and item.name.startswith("G"):
                continue
            link = right / item.name
            if not link.exists() and not link.is_symlink():
                link.symlink_to(item.resolve())
    exe = run / "madevent"
    if not exe.exists() and not exe.is_symlink():
        exe.symlink_to((proc / "madevent").resolve())
    return proc, run


def plan(source, dest, name, base_seed, target, min_points, dominant_points):
    proc, run = setup(source / ("ew4ljj_" + name) / "process", dest / name)
    channels = []
    for line in (proc / "symfact.dat").read_text().splitlines():
        channel, factor = line.split()
        if int(factor) <= 0:
            continue
        history = proc / ("G" + channel)
        fields = (history / "results.dat").read_text().splitlines()[0].split()
        channels.append((channel, int(factor), float(fields[9]) * int(factor)))
    total = sum(row[2] for row in channels)
    jobs = []
    if len(channels) != 876 or total <= 0:
        raise ValueError("Expected the complete 876-chart electroweak integration")
    for chart_index, (chart, factor, xs) in enumerate(channels):
        wanted = target * xs / total
        copies = max(1, math.ceil(wanted / 38))
        points = min(dominant_points, max(min_points, math.ceil(85 * wanted / copies)))
        for rep in range(copies):
            jobs.append(
                {
                    "flavour": name,
                    "chart": chart,
                    "factor": factor,
                    "pilot_pb": xs,
                    "copies": copies,
                    "replica": rep,
                    "points": points,
                    "seed": base_seed + chart_index + len(channels) * rep,
                    "source": str(proc),
                    "pdir": str(run),
                }
            )
    return jobs


def generate(job):
    source = Path(job["source"])
    pdir = Path(job["pdir"])
    dest = pdir / ("G" + job["chart"] + "-r" + str(job["replica"]))
    marker = dest / "complete.json"
    if marker.exists():
        record = json.loads(marker.read_text())
        if any(record[key] != value for key, value in job.items()):
            raise ValueError(
                f"New plan would reuse a different completed integration: {dest}"
            )
        return record
    if dest.exists():
        # A partial grid or results file changes MadEvent's starting state. Keep
        # the interrupted attempt and replay the original seed in an empty directory.
        dest.rename(dest.with_name(f"{dest.name}-interrupted-{time.time_ns()}"))
    dest.mkdir()
    (dest / "randinit").write_text("r=" + str(job["seed"]) + "\n")
    grid = source / ("G" + job["chart"]) / "ftn26"
    if grid.is_file():
        shutil.copyfile(grid, dest / "ftn25")
    text = f"{job['points']} 5 3\n0.10\n2\n1\n1\n{job['chart']}\n"
    (dest / "input_app.txt").write_text(text)
    with (dest / "native.log").open("w") as log:
        subprocess.run(
            [str(pdir / "madevent")],
            cwd=dest,
            input=text,
            text=True,
            stdout=log,
            stderr=subprocess.STDOUT,
            check=True,
        )
    header = (dest / "results.dat").read_text().splitlines()[0].split()
    native = dest / "events.lhe"
    count = 0
    if native.exists():
        with (
            native.open("rb") as src,
            gzip.open(dest / "events.lhe.gz", "wb", compresslevel=1) as out,
        ):
            for line in src:
                count += line.strip() == b"<event>"
                out.write(line)
        native.unlink()
    row = dict(
        **job,
        events=count,
        xsec_pb=float(header[9]) * job["factor"],
        err_pb=math.hypot(float(header[1]), float(header[2])) * job["factor"],
        grid=grid.is_file(),
    )
    if row["xsec_pb"] != 0 and not count:
        raise RuntimeError(f"nonzero chart without events: {dest}")
    temporary = marker.with_suffix(".partial")
    temporary.write_text(json.dumps(row, sort_keys=True) + "\n")
    temporary.replace(marker)
    return row


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("destination", type=Path)
    p.add_argument("--cores", type=int, default=72)
    p.add_argument(
        "--target",
        type=int,
        default=7300,
        help="Nominal event budget used to allocate chart work; the actual native yield varies.",
    )
    p.add_argument("--min-points", type=int, default=320)
    p.add_argument("--dominant-points", type=int, default=4000)
    p.add_argument("--seed", type=int, default=420019)
    p.add_argument(
        "--storage-tail",
        type=float,
        default=0.30,
        help="MadEvent final weighted-storage threshold. A value of 0.01 uses the original writer.",
    )
    a = p.parse_args()
    dest = a.destination.resolve()
    dest.mkdir(parents=True, exist_ok=True)
    with (dest / ".generation.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        run_campaign(a, dest)


def run_campaign(a, dest):
    jobs = []
    for i, flavour in enumerate(("4e", "4mu")):
        jobs.extend(
            plan(
                a.source.resolve(),
                dest,
                flavour,
                a.seed + 100000 * i,
                a.target,
                a.min_points,
                a.dominant_points,
            )
        )
    jobs.sort(key=lambda j: -j["pilot_pb"])
    from ew_native_storage import activate_writer, build_native_writer

    policy = dest / "storage-policy.json"
    if policy.exists() and json.loads(policy.read_text())["tail"] != a.storage_tail:
        raise ValueError("New native storage settings require another output directory")
    for flavour in ("4e", "4mu"):
        sample = next(j for j in jobs if j["flavour"] == flavour)
        pdir = Path(sample["pdir"])
        proc = Path(sample["source"]).parents[1]
        if a.storage_tail != 0.01:
            binary = build_native_writer(
                proc, dest / "writers" / flavour, a.storage_tail
            )
            activate_writer(pdir, binary)
    if not policy.exists():
        policy.write_text(
            json.dumps(
                {
                    "tail": a.storage_tail,
                    "replay": [],
                    "semantics": "All packets start natively at the specified final storage threshold.",
                },
                indent=2,
            )
            + "\n"
        )
    planfile = dest / "plan.json"
    if planfile.exists() and json.loads(planfile.read_text()) != jobs:
        raise ValueError(f"Existing production has a different plan: {planfile}")
    if not planfile.exists():
        temporary = planfile.with_suffix(".partial")
        temporary.write_text(json.dumps(jobs, indent=1) + "\n")
        temporary.replace(planfile)
    print("planned", len(jobs), "native subprocess runs", flush=True)
    failures = []
    with ThreadPoolExecutor(a.cores) as pool:
        futures = {pool.submit(generate, job): job for job in jobs}
        for future in as_completed(futures):
            job = futures[future]
            try:
                row = future.result()
                print(
                    "ok",
                    job["flavour"],
                    job["chart"],
                    job["replica"],
                    row["events"],
                    row["xsec_pb"],
                    flush=True,
                )
            except (
                OSError,
                ValueError,
                IndexError,
                RuntimeError,
                subprocess.SubprocessError,
            ) as exc:
                failures.append(job)
                print("FAIL", job, repr(exc), flush=True)
    if failures:
        raise RuntimeError(f"{len(failures)} native jobs incomplete; see log")


if __name__ == "__main__":
    main()
