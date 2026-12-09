"""Publish the physical native events, their shower inputs and detector projections to the SSC student share."""

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "fourlepton"))
from publish import digest, publish


def archive(a):
    files = {}
    prefix = "independent-direct-20261208/"
    files[prefix + "earlier-mixed/SHA256SUMS-direct-ew4ljj_mixed-v1"] = (
        a.destination / "SHA256SUMS-direct-ew4ljj_mixed-v1"
    )
    for family in ("ew-parallel", "samples"):
        for name in ("ew4ljj_4e", "ew4ljj_4mu"):
            raw = a.campaign / family / name
            audit = a.detector / "short" / name / family
            folder = prefix + f"earlier-short/{family}/{name}/"
            for file in (
                "generate.log",
                "projection-error.log",
                "process/Events/pilot/unweighted_events.lhe.gz",
                "process/Events/pilot/pilot_tag_1_banner.txt",
            ):
                files[folder + file] = raw / file
            for file in (
                "projection.json",
                "gem.csv",
                "observables.csv",
                "source-map.npz",
                "hard-ids.npz",
            ):
                files[folder + file] = audit / file
            short_projection = json.loads((audit / "projection.json").read_text())
            for attempt in short_projection["source_audit"]["attempts"]:
                part = f"retry-{attempt['attempt']}-" if attempt["attempt"] else ""
                for name_in_shower in ("events/signal.root", "signal.in", "shower.log"):
                    file = part + "shower/" + name_in_shower
                    files[folder + file] = audit / file
                if part:
                    for filename in ("hard.lhe.gz", "source-map.npz"):
                        files[folder + part + filename] = audit / (part + filename)
    for name in ("ew4ljj_mixed", "ew4ljj_4e", "ew4ljj_4mu"):
        job = a.detector / name
        record = json.loads((job / "projection.json").read_text())
        mixed = name == "ew4ljj_mixed"
        old = a.campaign / "ew-parallel" / name
        release = a.hard / name.removeprefix("ew4ljj_")
        lhe = (
            old / "process/Events/pilot/unweighted_events.lhe.gz"
            if mixed
            else release / "events.lhe.gz"
        )
        base = "independent-direct-20261208/" + name + "/"
        if digest(lhe) != record["generation"]["source_sha256"]:
            raise ValueError(f"Wrong native hard events for {name}")
        files[base + "hard/events.lhe.gz"] = lhe
        if not mixed:
            g = record["generation"]
            for file in (
                "fit-sources.csv.gz",
                "chart-normalizations.csv",
                "projection-pilot-normalization.json",
            ):
                files[base + "detector/" + file] = job / file
            for filename, key in (
                ("sources.csv.gz", "weight_table_sha256"),
                ("charts.csv", "chart_table_sha256"),
            ):
                if digest(release / filename) != g[key]:
                    raise ValueError(
                        f"Hard-event weight metadata changed for {name}/{filename}"
                    )
            if (
                json.loads((release / "summary.json").read_text())
                != g["generation_summary"]
            ):
                raise ValueError(f"Hard-event generation receipt changed for {name}")
            for filename in ("sources.csv.gz", "charts.csv", "summary.json"):
                files[base + "hard/" + filename] = release / filename
            files[base + "detector/transport.lhe.gz"] = job / "transport.lhe.gz"
        for filename in ("run_card.dat", "param_card.dat", "proc_card_mg5.dat"):
            source = old / "process/Cards" / filename
            if (
                not mixed
                and digest(source)
                != record["generation"]["generation_summary"]["card_sha256"][filename]
            ):
                raise ValueError(f"Hard-process card mismatch for {name}/{filename}")
            files[base + "cards/" + filename] = source
        for filename in (
            "gem.csv",
            "observables.csv",
            "projection.json",
            "hard-ids.npz",
        ):
            files[base + "detector/" + filename] = job / filename
        for attempt in record["source_audit"]["attempts"]:
            label = f"retry-{attempt['attempt']}-" if attempt["attempt"] else ""
            shower = old / "shower" if mixed and not label else job / (label + "shower")
            if digest(shower / "events/signal.root") != attempt["root_sha256"]:
                raise ValueError(f"Unverified detector file for {name}/{label}")
            if label:
                files[base + "detector/" + label + "hard.lhe.gz"] = job / (
                    label + "hard.lhe.gz"
                )
            shower_files = (
                "signal.in",
                "signal.out",
                "shower.log",
                "events/signal.root",
            )
            chunks = attempt.get("shards", [])
            chained = attempt.get("root_representation") == "ordered_relative_TChain"
            for chunk in chunks:
                sub = job / chunk["shard"]
                if (
                    digest(sub / "events.lhe.gz") != chunk["hard_sha256"]
                    or digest(sub / "shower/events/signal.root") != chunk["root_sha256"]
                ):
                    raise ValueError(
                        f"Unverified parallel detector file for {name}/{sub.name}"
                    )
                if chained:
                    link = f"detector/{sub.name}/shower/events/signal.root"
                    files[base + link] = sub / "shower/events/signal.root"
                for file in (
                    "events.lhe.gz",
                    "shower/signal.in",
                    "shower/signal.out",
                    "shower/shower.log",
                ):
                    files[base + f"detector/{sub.name}/" + file] = sub / file
            for filename in (
                ("events/signal.root", "chain-inputs.txt" if chained else "merge.log")
                if chunks
                else shower_files
            ):
                files[base + "detector/" + label + "shower/" + filename] = (
                    shower / filename
                )
            for filename in (
                "gem-entries.csv",
                "observables-entries.csv",
                "source-map.npz",
            ):
                files[base + "detector/" + label + filename] = job / (label + filename)
    for path in a.tools:
        if "independent-direct-20261208/tools/" + path.name in files:
            raise ValueError("Duplicate tool basename")
        files["independent-direct-20261208/tools/" + path.name] = path
    files["independent-direct-20261208/spectra.json"] = a.spectra
    files["independent-direct-20261208/spectra-pilot-normalization.json"] = (
        a.spectra.with_name("spectra-pilot-normalization.json")
    )
    checked_tools = a.detector.parent / "detector-tools"
    for file in (
        "observables_chain",
        "observables.cc",
        "gem_cutflow.cc",
        "archived_candidates.hh",
    ):
        files[prefix + "tools/chain/" + file] = checked_tools / file
    check = a.detector / "chain-regression"
    execution = {}
    for n in ("ew4ljj_4e", "ew4ljj_4mu"):
        intervals = []
        for folder in sorted((a.detector / n).glob("shard-*/shower")):
            intervals.append(
                [
                    folder.parent.name,
                    (folder / "signal.in").stat().st_mtime_ns,
                    (folder / "shower.log").stat().st_mtime_ns,
                ]
            )
        edges = [(start, 1) for _, start, _ in intervals] + [
            (stop, -1) for _, _, stop in intervals
        ]
        active = peak = 0
        for _, increment in sorted(edges):
            active += increment
            peak = max(peak, active)
        execution[n] = {
            "peak_concurrent_native_showers": peak,
            "shower_start_stop_ns": intervals,
        }
    timing = check / "shower-concurrency.json"
    timing.write_text(json.dumps(execution, indent=2) + "\n")
    files[prefix + "validation/shower-concurrency.json"] = timing
    for file in (
        "comparison.json",
        "single-gem.csv",
        "chain-gem.csv",
        "single-observables.csv",
        "chain-observables.csv",
    ):
        files[prefix + "validation/later-shard/" + file] = check / file
    for n in ("ew4ljj_4e", "ew4ljj_4mu"):
        projection = json.loads((a.detector / n / "projection.json").read_text())
        if (
            digest(checked_tools / "observables_chain")
            != projection["source_audit"]["observables_binary_sha256"]
        ):
            raise ValueError(f"Wrong selected-observable binary for {n}")
        for file in (
            "comparison.json",
            "single-observables.csv",
            "chain-observables.csv",
        ):
            files[prefix + "validation/" + n + "/" + file] = check / n / file
    publish(files, a.destination, "direct-native-20261208-v1")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for field in ("campaign", "detector", "hard", "spectra", "destination"):
        p.add_argument(field, type=Path)
    p.add_argument("--tools", nargs="+", required=True, type=Path)
    archive(p.parse_args())
