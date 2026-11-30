"""Publish each completed independent EW shower and combine the first verified replica per flavour."""

import argparse
import json
from pathlib import Path
import sys
import time

from package import aggregate, CONTROLS, PROMPT

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "fourlepton"))
from publish import digest, publish


def freeze_job(job, destination):
    name = job.name
    row = json.loads((job / "projection.json").read_text())
    g = row["generation"]
    lhe = job / "process/Events/pilot/unweighted_events.lhe.gz"
    root = job / "shower/events/signal.root"
    if (
        g["name"] != name
        or g["generated"] != 2500
        or digest(lhe) != g["source_sha256"]
        or digest(root) != row["shower"]["root_sha256"]
    ):
        raise ValueError(f"Unverified hard or detector file for {job}")
    prefix = f"independent-direct/{name}/"
    files = {
        prefix + k: job / k
        for k in (
            "generation.json",
            "projection.json",
            "gem.csv",
            "regions.csv",
            "shower-complete.json",
            "shower/signal.in",
            "shower/signal.out",
            "shower/shower.log",
            "shower/events/signal.root",
            "process/Cards/run_card.dat",
            "process/Cards/param_card.dat",
            "process/Cards/proc_card_mg5.dat",
        )
    }
    for f in ("integration-options.json", "run.mg5"):
        if (job / f).is_file():
            files[prefix + f] = job / f
    files[prefix + "unweighted_events.lhe.gz"] = lhe
    files[prefix + "banner.txt"] = next(lhe.parent.glob("*banner.txt"))
    publish(files, destination, "direct-" + name + "-v1")
    return row


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("campaign", "destination", "output"):
        p.add_argument(k, type=Path)
    p.add_argument("--wait", action="store_true")
    p.add_argument("--poll-seconds", type=int, default=90)
    a = p.parse_args()
    names = [n for n in PROMPT if n.startswith("ew4ljj_")]
    state = a.campaign / "independent-direct-sources.json"
    selected = json.loads(state.read_text()) if state.exists() else {}
    while True:
        for name in names:
            if name in selected:
                continue
            candidates = [
                d / name
                for d in (a.campaign / "ew-parallel", a.campaign / "samples")
                if (d / name / "projection.json").is_file()
            ]
            if candidates:
                job = min(
                    candidates, key=lambda j: (j / "projection.json").stat().st_mtime
                )
                freeze_job(job, a.destination)
                selected[name] = str(job.resolve())
                tmp = state.with_suffix(".tmp")
                tmp.write_text(json.dumps(selected, indent=2) + "\n")
                tmp.replace(state)
        if len(selected) == len(names):
            break
        if not a.wait:
            return
        time.sleep(a.poll_seconds)
    rows = [
        json.loads(
            (
                Path(selected.get(n, a.campaign / "samples" / n)) / "projection.json"
            ).read_text()
        )
        for n in PROMPT + CONTROLS
    ]
    result = aggregate(rows)
    if result["pending_samples"]:
        raise ValueError("Missing native direct sample")
    result["scope"] = "complete_independent_unweighted"
    result["source_replica"] = {k: Path(v).parent.name for k, v in selected.items()}
    tmp = a.output.with_suffix(".tmp")
    tmp.write_text(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")
    tmp.replace(a.output)
    publish(
        {"independent-direct/spectra.json": a.output}, a.destination, "direct-eight-v1"
    )


if __name__ == "__main__":
    main()
