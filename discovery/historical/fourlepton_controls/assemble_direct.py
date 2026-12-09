"""Combine native detector projections with the other five rare prompt and three control samples."""

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from package import aggregate
from project import read_spectra, write_json


def read(path):
    return json.loads(path.read_text())


def verify(job):
    record = read(job / "projection.json")
    generation = record["generation"]
    known = {
        "hard-ids.npz": generation["source_ids_sha256"],
        "gem.csv": record["source_audit"]["gem_sha256"],
        "observables.csv": record["source_audit"]["observables_sha256"],
    }
    if generation.get("sampling") == "native_stratified":
        known.update(
            {
                "fit-sources.csv.gz": record["source_audit"]["fit_sources_sha256"],
                "chart-normalizations.csv": record["pilot_normalization_support"][
                    "chart_normalizations_sha256"
                ],
                "projection-pilot-normalization.json": record["source_audit"][
                    "pilot_projection_sha256"
                ],
            }
        )
    for filename, checksum in known.items():
        if hashlib.sha256((job / filename).read_bytes()).hexdigest() != checksum:
            raise ValueError(f"Checksum failure for {job / filename}")
    with np.load(job / "hard-ids.npz") as ids:
        points = set(ids["sha256"].tolist())
    if (
        len(points) != generation["generated"]
        or len(points) != record["source_audit"]["unique_matched_events"]
    ):
        raise ValueError(f"Missing native hard events in {job}")
    return record, points


def pool_short(replicas, output):
    """Use the actual number of events per replica as its pooling fraction."""
    output.mkdir(parents=True, exist_ok=True)
    count = sum(record["generation"]["generated"] for _, record in replicas)
    sigma = (
        sum(
            record["generation"]["generated"] * record["generation"]["cross_section_pb"]
            for _, record in replicas
        )
        / count
    )
    for filename in ("gem.csv", "observables.csv"):
        start = 0
        with (output / filename).open("w", newline="") as stream:
            writer = None
            for job, record in replicas:
                generation = record["generation"]
                with (job / filename).open() as f:
                    r = csv.DictReader(f)
                    if writer is None:
                        writer = csv.DictWriter(stream, fieldnames=r.fieldnames)
                        writer.writeheader()
                    for row in r:
                        row["source"] = int(row["source"]) + start
                        row["generator_weight"] = (
                            float(row["generator_weight"])
                            * generation["cross_section_pb"]
                            / sigma
                        )
                        writer.writerow(row)
                start += generation["generated"]
    info = [record["generation"] for _, record in replicas]
    result = read_spectra(output / "gem.csv", count, 1000 * sigma / count)
    result.update(
        generation={
            "name": info[0]["name"],
            "generated": count,
            "cross_section_pb": sigma,
        },
        cohorts=info,
        source_audits=[r["source_audit"] for _, r in replicas],
    )
    write_json(output / "projection.json", result)
    return result


def stratified_packet(rows, stratified, scope):
    pack = aggregate(rows)
    for window in pack["summary"].values():
        window["prompt_simultaneous95_upper_fb"] = None
        for process in stratified:
            window["processes"][process]["candidate_upper_fb"] = None
    pack["scope"] = scope
    pack["window_bound_method"] = (
        "The binomial event-count bound is unavailable for stratum-dependent native source weights."
    )
    return pack


def assemble(a):
    base = read(a.base)
    rows = list(base["prompt_samples"]) + list(base["control_samples"])
    if sorted(base["pending_samples"]) != ["ew4ljj_4e", "ew4ljj_4mu", "ew4ljj_mixed"]:
        raise ValueError("Expected five existing prompt and three control projections")
    points = set()
    folders = {}
    for job in a.jobs:
        row, ids = verify(job)
        if points & ids:
            raise ValueError(
                f"Duplicate physical hard points across input projections at {job}"
            )
        points.update(ids)
        name = row["generation"]["name"]
        folders.setdefault(name, []).append((job, row))
    if set(folders) != set(base["pending_samples"]):
        raise ValueError("The independent projections must cover all three flavours")
    a.output.mkdir(parents=True, exist_ok=True)
    for name, replicas in folders.items():
        if a.short and len(replicas) > 1:
            rows.append(pool_short(replicas, a.output / name))
        else:
            row = replicas[0][1]
            if len(replicas) != 1 or row["generation"]["generated"] < 2500:
                raise ValueError(f"Expected a complete independent sample for {name}")
            generation = row["generation"]
            if generation.get("sampling") == "native_stratified":
                receipt = generation["generation_summary"]
                if (
                    receipt["partial_detector_test"]
                    or receipt["disjoint_charts"] != 876
                ):
                    raise ValueError(
                        f"Native phase-space coverage incomplete for {name}"
                    )
            rows.append(row)
    stratified = {
        row["generation"]["name"]
        for row in rows
        if row["generation"].get("sampling") == "native_stratified"
    }
    if stratified:
        alternate = {
            name: read(folders[name][0][0] / "projection-pilot-normalization.json")
            for name in stratified
        }
        alt_rows = [alternate.get(row["generation"]["name"], row) for row in rows]
        check = stratified_packet(
            alt_rows, stratified, "independent_native_pilot_normalization_stress"
        )
        write_json(a.output / "spectra-pilot-normalization.json", check)
        pack = stratified_packet(rows, stratified, "complete_independent_stratified")
    else:
        pack = aggregate(rows)
        pack["scope"] = (
            "diagnostic_short_native_cohorts"
            if a.short
            else "complete_independent_unweighted"
        )
    if pack["pending_samples"]:
        raise ValueError("Missing background processes")
    write_json(a.output / "spectra.json", pack)
    if a.verify_against:
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
        from reproduce import compare

        for filename in ["spectra.json"] + (
            ["spectra-pilot-normalization.json"] if stratified else []
        ):
            compare(
                read(a.verify_against / filename), read(a.output / filename), filename
            )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "jobs", type=Path, nargs="+", help="Audited per-cohort detector directories"
    )
    p.add_argument(
        "--base", type=Path, default=Path(__file__).with_name("spectra.json")
    )
    p.add_argument("--output", type=Path, required=True)
    p.add_argument(
        "--verify-against",
        type=Path,
        help="Compare the rebuilt physics records with an existing compact release using the repository's cross-platform numerical tolerance",
    )
    p.add_argument(
        "--short",
        action="store_true",
        help="Diagnostic pooling of under-generated pilot replicas",
    )
    assemble(p.parse_args())
