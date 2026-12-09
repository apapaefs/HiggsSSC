"""Archive the actual MadEvent exports, input grids, seeds and signed native chart records."""

import argparse
import csv
import hashlib
import json
import re
import shutil
import subprocess
from pathlib import Path

from ew_native_release import events, ew_event


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def tar(directory, names, destination):
    partial = destination.with_suffix(".partial")
    args = [
        "tar",
        "--no-recursion",
        "--sort=name",
        "--mtime=@0",
        "--owner=0",
        "--group=0",
        "--numeric-owner",
        "-I",
        "gzip -n -1",
        "-cf",
        str(partial),
        "-C",
        str(directory),
        "--null",
        "-T",
        "-",
    ]
    subprocess.run(
        args, input=b"".join(str(p).encode() + b"\0" for p in sorted(names)), check=True
    )
    subprocess.run(["gzip", "-t", str(partial)], check=True)
    partial.replace(destination)


def archive_inputs(campaign, archive):
    jobs = json.loads((campaign / "plan.json").read_text())
    for flavour in ("4e", "4mu"):
        job = next(j for j in jobs if j["flavour"] == flavour)
        process = Path(job["source"]).parents[1]
        output = archive / f"native-export-and-grids-{flavour}.tar.gz"
        if output.exists():
            continue
        names = []
        for src in process.rglob("*"):
            local = src.relative_to(process)
            if any(
                re.fullmatch(r"G\d+(?:\.\d+)?", part) for part in local.parts[:-1]
            ) and src.name not in ("results.dat", "ftn26"):
                continue
            if src.name == "madevent.tar.gz" or "HTML" in local.parts:
                continue
            if src.is_symlink() and not src.resolve().is_relative_to(process):
                raise ValueError(f"External dependency in student export: {src}")
            names.append(src.relative_to(process.parents[1]))
        tar(process.parents[1], names, output)


def archive_error_probe(campaign, archive):
    probe = campaign / "error-probe"
    destination = archive / "error-probe"
    destination.mkdir(exist_ok=True)
    manifest = destination / "SHA256SUMS-error-probe-20261208-v1"
    if manifest.exists():
        if digest(probe / "summary.json") != digest(destination / "summary.json"):
            raise ValueError("Conflicting error-probe snapshot")
        subprocess.run(["sha256sum", "-c", manifest.name], cwd=destination, check=True)
        return
    jobs = json.loads((probe / "plan.json").read_text())
    if len(jobs) != 8 or len({j["seed"] for j in jobs}) != 8:
        raise ValueError("Incomplete error-probe seed plan")
    names = []
    native_states = set()
    for flavour in ("4e", "4mu"):
        for log in (campaign / flavour).glob("SubProcesses/P*/G*-r*/native.log"):
            state = re.search(
                r"Ranmar initialization seeds\s+(\d+)\s+(\d+)", log.read_text()
            )
            if state:
                native_states.add(state.groups())
    probe_states = []
    for job in jobs:
        folder = Path(job["pdir"]) / f"G{job['chart']}-r{job['replica']}"
        state = re.search(
            r"Ranmar initialization seeds\s+(\d+)\s+(\d+)",
            (folder / "native.log").read_text(),
        )
        if (
            not state
            or state.groups() in native_states
            or state.groups() in probe_states
        ):
            raise ValueError(
                f"Error-probe run lacks an independent initial RNG state: {folder}"
            )
        probe_states.append(state.groups())
        for name in (
            "complete.json",
            "input_app.txt",
            "randinit",
            "results.dat",
            "native.log",
            "events.lhe.gz",
        ):
            path = folder / name
            if not path.is_file():
                raise ValueError(f"Missing error-probe packet member {path}")
            names.append(path.relative_to(probe))
    tar(probe, names, destination / "native-chart-packets.tar.gz")
    (destination / "rng-audit.json").write_text(
        json.dumps(
            {
                "nominal_rng_states_checked": len(native_states),
                "probe_states": probe_states,
                "shared_states": 0,
            },
            indent=2,
        )
        + "\n"
    )
    for name in ("plan.json", "baseline.json", "summary.json"):
        shutil.copyfile(probe / name, destination / name)
    shutil.copyfile(
        Path(__file__).with_name("ew_native_error_probe.py"),
        destination / "ew_native_error_probe.py",
    )
    partial = manifest.with_suffix(".partial")
    partial.write_text(
        "".join(
            f"{digest(f)}  {f.name}\n"
            for f in sorted(destination.iterdir())
            if f.is_file() and f not in (manifest, partial)
        )
    )
    partial.replace(manifest)
    subprocess.run(["sha256sum", "-c", manifest.name], cwd=destination, check=True)


def archive_outputs(campaign, archive):
    manifest = archive / "SHA256SUMS-native-generation-20261208-v1"
    if manifest.exists():
        comparisons = [(campaign / "plan.json", archive / "plan.json")]
        comparisons.extend(
            (campaign / "release" / f / "charts.csv", archive / (f + "-charts.csv"))
            for f in ("4e", "4mu")
        )
        if any(
            digest(current) != digest(published) for current, published in comparisons
        ):
            raise ValueError(
                "Existing archive describes a different native sample; choose a new archive directory"
            )
        subprocess.run(["sha256sum", "-c", manifest.name], cwd=archive, check=True)
        return
    canonical = campaign / "canonical"
    plan = json.loads((canonical / "plan.json").read_text())
    runs = Path(plan[0]["source"]).parents[4]
    seen = set()
    populations = {}
    rng = set()
    for flavour in ("4e", "4mu"):
        with (campaign / "release" / flavour / "charts.csv").open() as f:
            for row in csv.DictReader(f):
                pair = (row["ranmar_ij"], row["ranmar_kl"])
                if pair == ("", ""):
                    continue
                if pair in rng:
                    raise ValueError(
                        f"Reused RANMAR initialization between flavours: {pair}"
                    )
                rng.add(pair)
        sources = {"release": campaign / "release" / flavour / "events.lhe.gz"}
        for label in ("samples", "ew-parallel"):
            sources[label] = (
                runs
                / label
                / ("ew4ljj_" + flavour)
                / "process/Events/pilot/unweighted_events.lhe.gz"
            )
        for label, lhe in sources.items():
            count = 0
            for head, body in events(lhe):
                _, identity = ew_event(body, int(head[0]), flavour)
                if identity in seen:
                    raise ValueError(f"Reused final-state hard momenta in {lhe}")
                seen.add(identity)
                count += 1
            populations[label + "/" + flavour] = count
    audit = {
        "unique_native_ranmar_states": len(rng),
        "unique_native_final_state_momenta": len(seen),
        "source_counts": populations,
        "duplicate_hard_final_state_momenta": 0,
        "comparison": "Sorted six final-state four-vectors, 10 significant digits, across both complete flavours and the four short same-flavour pilots.",
    }
    (archive / "hard-independence.json").write_text(json.dumps(audit, indent=2) + "\n")
    names = []
    for job in plan:
        src = Path(job["pdir"]) / f"G{job['chart']}-r{job['replica']}"
        for name in (
            "complete.json",
            "input_app.txt",
            "randinit",
            "native.log",
            "events.lhe.gz",
            "results.dat",
            "verified.json",
        ):
            f = src / name
            if f.exists():
                names.append(f.relative_to(campaign))
    names.extend(
        Path(n)
        for n in (
            "plan.json",
            "canonical/plan.json",
            "storage-policy.json",
            "generation.log",
            "replay.log",
            "storage-switch.log",
            "storage-pilot.log",
            "priority-replays.log",
            "priority-transition.log",
            "switch_native.py",
            "priority_replays.py",
            "prioritize_idle.py",
            "test_storage.py",
            "validate_export.py",
        )
    )
    for f in ("4e", "4mu"):
        writers = campaign / "writers" / f / "SubProcesses" / "P1_qq_llllqq"
        names.extend(
            (writers / n).relative_to(campaign)
            for n in ("storage.json", "run_config.inc", "unwgt.f")
        )
        copy = campaign / "release" / f
        for n in (
            "charts.csv",
            "chart-totals.csv",
            "storage-pairs.csv",
            "unweighted-indices.csv.gz",
        ):
            if (copy / n).exists():
                shutil.copyfile(copy / n, archive / (f + "-" + n))
    tar(campaign, names, archive / "native-chart-packets.tar.gz")
    for f in Path(__file__).resolve().parent.glob("ew_native_*.py"):
        shutil.copyfile(f, archive / f.name)
    readme = Path(__file__).resolve().with_name("native-generation.md")
    shutil.copyfile(readme, archive / readme.name)
    for name in ("storage-policy.json", "plan.json", "student-export-validation.json"):
        shutil.copyfile(campaign / name, archive / name)
    temp = manifest.with_suffix(".partial")
    temp.write_text(
        "".join(
            f"{digest(f)}  {f.name}\n"
            for f in sorted(archive.iterdir())
            if f.is_file() and f not in (manifest, temp)
        )
    )
    temp.replace(manifest)
    subprocess.run(["sha256sum", "-c", manifest.name], cwd=archive, check=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("campaign", type=Path)
    p.add_argument("archive", type=Path)
    p.add_argument("--inputs-only", action="store_true")
    p.add_argument("--error-probe-only", action="store_true")
    args = p.parse_args()
    dest = args.archive.resolve()
    dest.mkdir(exist_ok=True, parents=True)
    if args.error_probe_only:
        archive_error_probe(args.campaign.resolve(), dest)
    else:
        archive_inputs(args.campaign.resolve(), dest)
        if not args.inputs_only:
            archive_outputs(args.campaign.resolve(), dest)
