"""Verify and select same-seed native packets after changing MadEvent's event storage.

Only the finite set in storage-policy.json is replayed. Nominal use is one packet
per chart and seed. No records from the earlier storage setting enter the release.
"""

import argparse
import json
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from ew_native_campaign import generate, setup
from ew_native_release import events, ew_event
from ew_native_storage import activate_writer


def job_folder(job):
    return Path(job["pdir"]) / f"G{job['chart']}-r{job['replica']}"


def keys(folder, flavour):
    f = folder / "events.lhe.gz"
    if not f.exists():
        return set()
    return {ew_event(body, int(head[0]), flavour)[1] for head, body in events(f)}


def replay(job, pdir):
    source = job_folder(job)
    revised = {**job, "pdir": str(pdir)}
    dest = job_folder(revised)
    if (dest / "verified.json").exists():
        return
    # An in-flight old packet can finish after its new twin. Wait for its marker
    # only after completing generation, while the heavy-work core is available.
    new = generate(revised)
    while not (source / "complete.json").exists():
        time.sleep(10)
    old = json.loads((source / "complete.json").read_text())
    old_result = (source / "results.dat").read_text().splitlines()[0].split()
    new_result = (dest / "results.dat").read_text().splitlines()[0].split()
    native_fields_equal = all(
        old_result[i] == new_result[i] for i in (0, 1, 2, 3, 4, 5, 9)
    )
    original = keys(source, job["flavour"])
    updated = keys(dest, job["flavour"])
    report = {
        "chart": job["chart"],
        "flavour": job["flavour"],
        "seed": job["seed"],
        "replica": job["replica"],
        "native_rate_error_and_points_unchanged": native_fields_equal,
        "original_events": len(original),
        "new_events": len(updated),
        "shared": len(original & updated),
        "same_seed_subset": original <= updated,
        "old_xsec_pb": old["xsec_pb"],
        "new_xsec_pb": new["xsec_pb"],
    }
    (dest / "paired.json").write_text(json.dumps(report, sort_keys=True) + "\n")
    if not native_fields_equal or not original <= updated:
        raise ValueError(f"Pair check failed {dest}: {report}")
    (dest / "verified.json").write_text(json.dumps(report, sort_keys=True) + "\n")


def active_generators():
    ps = subprocess.run(
        ["ps", "-C", "madevent", "-o", "pid="],
        capture_output=True,
        text=True,
        check=False,
    )
    if ps.returncode not in (0, 1):
        raise RuntimeError(ps.stderr)
    return len(ps.stdout.split())


def canonical(root, plan, early):
    target = root / "canonical"
    target.mkdir(exist_ok=True)
    merged = []
    for j in plan:
        k = (j["flavour"], j["chart"], j["replica"])
        pdir = Path(j["pdir"])
        f = j["flavour"]
        if k in early:
            pdir = root / "replay" / f / "SubProcesses" / pdir.name
        actual = {**j, "pdir": str(pdir)}
        src = job_folder(actual)
        if k in early and not (src / "verified.json").exists():
            raise RuntimeError(f"Missing verification {src}")
        if not (src / "complete.json").exists():
            raise RuntimeError(f"Missing native packet {src}")
        dst = target / f / "SubProcesses" / pdir.name / src.name
        dst.parent.mkdir(exist_ok=True, parents=True)
        if not dst.exists():
            dst.symlink_to(src, target_is_directory=True)
        if dst.resolve() != src.resolve():
            raise RuntimeError(f"Canonical directory collision at {dst}")
        merged.append(actual)
    if not (target / "storage-policy.json").exists():
        (target / "storage-policy.json").symlink_to(root / "storage-policy.json")
    temporary = target / "plan.partial"
    temporary.write_text(json.dumps(merged, indent=1) + "\n")
    temporary.replace(target / "plan.json")
    return target


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("--max-generators", type=int, default=75)
    a = p.parse_args()
    root = a.root.resolve()
    policy = json.loads((root / "storage-policy.json").read_text())
    plan = json.loads((root / "plan.json").read_text())
    early = {tuple(x) for x in policy["replay"]}
    chosen = [j for j in plan if (j["flavour"], j["chart"], j["replica"]) in early]
    if len(chosen) != len(early):
        raise ValueError("Replay plan and original plan disagree")

    def original_duration(job):
        folder = job_folder(job)
        marker = folder / "complete.json"
        finished = marker.stat().st_mtime if marker.exists() else time.time()
        return finished - (folder / "input_app.txt").stat().st_mtime

    # These runs repeat the same phase-space evaluations, so the original wall
    # time gives a direct cost estimate. Start the longest integrations first.
    chosen.sort(key=original_duration, reverse=True)
    runs = {}
    for f in ("4e", "4mu"):
        sample = next(j for j in chosen if j["flavour"] == f)
        process = Path(sample["source"]).parents[1]
        _, pdir = setup(process, root / "replay" / f)
        activate_writer(
            pdir, root / "writers" / f / "SubProcesses" / pdir.name / "madevent"
        )
        runs[f] = pdir
    wait = []
    done = 0
    with ThreadPoolExecutor(a.max_generators) as pool:
        while chosen or wait:
            ready = [f for f in wait if f.done()]
            for fut in ready:
                fut.result()
                wait.remove(fut)
                done += 1
                print("paired", done, "of", len(early), flush=True)
            room = max(
                0,
                min(
                    a.max_generators - active_generators(), a.max_generators - len(wait)
                ),
            )
            launch = []
            for job in chosen:
                if len(launch) >= room:
                    break
                folder = job_folder(job)
                priority = (
                    root
                    / "priority-replay"
                    / job["flavour"]
                    / "SubProcesses"
                    / folder.parent.name
                    / folder.name
                )
                nominal = runs[job["flavour"]] / folder.name
                if priority.exists() and not nominal.exists():
                    continue
                launch.append(job)
            for job in launch:
                wait.append(pool.submit(replay, job, runs[job["flavour"]]))
                chosen.remove(job)
            if wait or chosen:
                time.sleep(5)
    while not all((job_folder(j) / "complete.json").exists() for j in plan):
        time.sleep(10)
    print("canonical", canonical(root, plan, early), flush=True)


if __name__ == "__main__":
    main()
