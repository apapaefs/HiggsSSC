"""Reconstruct independent native EW LHE events and audit every shower against its six hard vectors."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import os
import subprocess
import sys
import tempfile
from collections import defaultdict
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from contextlib import contextmanager
from pathlib import Path

import numpy as np
import uproot
from ew_matrix import particles
from project import WINDOWS, read_spectra, write_json
from scipy.spatial import cKDTree


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        while data := f.read(4 * 1024 * 1024):
            h.update(data)
    return h.hexdigest()


def canonical(ids, four_vectors):
    order = np.lexsort((four_vectors[:, 0], ids))
    return np.column_stack((ids[order], four_vectors[order]))


def hard_inputs(lhe, name):
    vectors, weights = [], []
    flavour = {
        "ew4ljj_mixed": [11, 11, 13, 13],
        "ew4ljj_4e": [11] * 4,
        "ew4ljj_4mu": [13] * 4,
    }[name]
    for ids, status, four, weight, _ in particles(lhe):
        ids, four = ids[status == 1], four[status == 1]
        if (
            len(ids) != 6
            or sorted(abs(p) for p in ids if abs(p) in (11, 13)) != flavour
        ):
            raise ValueError("Unexpected direct EW external state")
        vectors.append(canonical(ids, four))
        weights.append(weight)
    if not vectors or not np.isfinite(weights).all():
        raise ValueError("Expected a finite native hard-event weight for every source")
    with gzip.open(lhe, "rt") as f:
        for line in f:
            if line.strip() == "<init>":
                init = next(f).split()
                if list(map(float, init[2:4])) != [20000.0, 20000.0]:
                    raise ValueError("Unexpected beam energy")
                rows = [next(f).split() for _ in range(int(init[-1]))]
                break
        else:
            raise ValueError("Missing LHE cross-section normalization")
    vec = np.asarray(vectors)
    if len(np.unique(vec.reshape(len(vec), -1), axis=0)) != len(vec):
        raise ValueError("Repeated physical hard point before showering")
    return vec, rows, np.asarray(weights)


def identify(root, hard, lookup):
    with uproot.open(root) as f:
        tree = f["Data"]
        if np.any(tree["numoutgoing"].array(library="np") != 6):
            raise ValueError("Wrong number of external partons in ROOT")
        if not np.allclose(
            tree["evweight"].array(library="np"), 1.0, rtol=1e-7, atol=0
        ):
            raise ValueError("Unexpected ROOT generator-weight convention")
        indices = []
        worst = 0.0
        for row in tree["partons"].iterate(step_size=500, library="np"):
            # Uproot leaf-branch iteration returns the branch inside a dictionary.
            block = row["partons"]
            actual = np.asarray([canonical(r[4, :6], r[:4, :6].T) for r in block])
            _, ids = lookup.query(actual[:, :, 1])
            reference = hard[ids]
            np.testing.assert_array_equal(actual[:, :, 0], reference[:, :, 0])
            np.testing.assert_allclose(
                actual[:, :, 1:], reference[:, :, 1:], rtol=3e-6, atol=2e-6
            )
            worst = max(
                worst, float(np.max(abs(actual[:, :, 1:] - reference[:, :, 1:])))
            )
            indices.extend(ids.tolist())
    return indices, worst


@contextmanager
def compressed_text(output):
    with (
        output.open("wb") as raw,
        gzip.GzipFile(
            filename="", fileobj=raw, mode="wb", mtime=0, compresslevel=3
        ) as zipped,
        io.TextIOWrapper(zipped) as dst,
    ):
        yield dst


def transport(source, output, ids=None, common_weight=None):
    """Keep complete native event blocks. Optional unit-weight transport preserves the shower kinematics."""
    selected = None if ids is None else set(ids)
    idx = -1
    inside = False
    header = False
    with gzip.open(source, "rt") as src, compressed_text(output) as dst:
        for line in src:
            if line.strip() == "<init>" and common_weight is not None:
                dst.write(line)
                beam = next(src)
                if int(beam.split()[-1]) != 1:
                    raise ValueError(
                        "The native detector transport requires a single merged LHE process"
                    )
                dst.write(beam)
                process = next(src).split()
                process[2] = f"{common_weight:.16e}"
                dst.write(" ".join(process) + "\n")
                continue
            if header and common_weight is not None:
                values = line.split()
                values[2] = f"{common_weight:.16e}"
                line = " " + " ".join(values) + "\n"
            header = line.strip() == "<event>"
            if header:
                idx += 1
                inside = True
            if not inside or selected is None or idx in selected:
                dst.write(line)
            if line.strip() == "</event>":
                inside = False


def split_transport(source, folders, edges):
    """Split the merged LHE in one pass while preserving complete native event blocks."""
    with gzip.open(source, "rt") as src:
        header = []
        for line in src:
            if line.strip() == "<event>":
                break
            header.append(line)
        for shard, first, stop in zip(folders, edges, edges[1:]):
            shard.mkdir(parents=True, exist_ok=True)
            with compressed_text(shard / "events.lhe.gz") as dst:
                dst.writelines(header)
                for _ in range(first, stop):
                    if line.strip() != "<event>":
                        raise ValueError("Unexpected native LHE event boundary")
                    dst.write(line)
                    for line in src:
                        dst.write(line)
                        if line.strip() == "</event>":
                            break
                    line = next(line for line in src if line.strip())
                dst.write("</LesHouchesEvents>\n")
        if line.strip() != "</LesHouchesEvents>":
            raise ValueError(
                "LHE chunks did not consume exactly the native source count"
            )


def csv_rows(path, accept, relative):
    with path.open() as f:
        for row in csv.DictReader(f):
            idx = int(row["source"])
            if idx in accept:
                row["source"] = accept[idx]
                if relative is not None:
                    row["generator_weight"] = (
                        float(row["generator_weight"]) * relative[accept[idx]]
                    )
                yield row


def shower(a, source, root, seed):
    if not root.exists():
        subprocess.run(
            [
                sys.executable,
                str(a.shower),
                str(source),
                str(a.template),
                str(root.parent.parent),
                "--seed",
                str(seed),
            ],
            check=True,
        )


def chain_file(destination, paths, expected, output):
    """Save a portable ordered index of native ROOT files for the GEM executable."""
    import ROOT

    previous = Path.cwd()
    try:
        os.chdir(destination)
        chain = ROOT.TChain("Data")
        for path in paths:
            chain.Add(str(path.relative_to(destination)))
        if chain.GetEntries() != expected:
            raise ValueError("The ROOT chain changed the native shower count")
        if not output.exists():
            temp = output.with_name("building-index.root")
            file = ROOT.TFile.Open(str(temp), "RECREATE")
            chain.Write("Data")
            file.Close()
            temp.replace(output)
        (output.parents[1] / "chain-inputs.txt").write_text(
            "".join(f"{p.relative_to(destination)}\n" for p in paths)
        )
    finally:
        os.chdir(previous)


def shower_chunks(a, source, destination, seed, count, workers, chained):
    """Make disjoint contiguous LHE blocks and combine their native shower entries in order."""

    paired = not a.workers and a.weights and workers == 20
    blocks = min(80, (count + 3999) // 4000) if paired else workers
    edges = np.linspace(0, count, blocks + 1, dtype=int).tolist()

    def chunk(index):
        first, last = edges[index : index + 2]
        shard = destination / f"shard-{index:02}"
        hard = shard / "events.lhe.gz"
        result = shard / "shower/events/signal.root"
        sub_seed = seed + 1009 * (index + 1)
        shower(a, hard, result, sub_seed)
        # The physical-vector audit below follows this same entry order.
        with uproot.open(result) as f:
            nroot = f["Data"].num_entries
        return {
            "shard": shard.name,
            "seed": sub_seed,
            "source_first": first,
            "source_stop": last,
            "hard_sha256": sha(hard),
            "root_entries": nroot,
            "root_sha256": sha(result),
        }

    split_transport(
        source, [destination / f"shard-{i:02}" for i in range(blocks)], edges
    )
    other = "ew4ljj_4mu" if a.name == "ew4ljj_4e" else "ew4ljj_4e"
    other_shower = destination.parent / other / "shower/events/signal.root"
    ceiling = 2 * workers if paired else workers
    chunks = [None] * blocks
    peak_workers = 0
    with ThreadPoolExecutor(ceiling) as pool:
        next_block = 0
        running = {}
        while next_block < blocks or running:
            limit = ceiling if paired and other_shower.exists() else workers
            while next_block < blocks and len(running) < limit:
                running[pool.submit(chunk, next_block)] = next_block
                next_block += 1
            peak_workers = max(peak_workers, len(running))
            completed, _ = wait(running, return_when=FIRST_COMPLETED)
            for job in completed:
                chunks[running.pop(job)] = job.result()
    folder = destination / "shower/events"
    folder.mkdir(parents=True, exist_ok=True)
    root = folder / "signal.root"
    inputs = [destination / c["shard"] / "shower/events/signal.root" for c in chunks]
    total = sum(c["root_entries"] for c in chunks)
    if chained:
        chain_file(destination, inputs, total, root)
        return chunks, peak_workers
    if not root.exists():
        temp = folder / "merging.root"
        with (folder.parent / "merge.log").open("w") as log:
            subprocess.run(
                ["hadd", "-f", str(temp), *map(str, inputs)],
                stdout=log,
                stderr=subprocess.STDOUT,
                check=True,
            )
        temp.replace(root)
    with uproot.open(root) as f:
        if f["Data"].num_entries != total:
            raise ValueError("Native shower merge changed the entry count")
    return chunks, peak_workers


def in_fit_peak(row):
    lo, hi = (123.0, 127.0) if int(row["channel"]) == 1 else (122.5, 127.5)
    return lo <= float(row["mass_gev"]) < hi


def chart_errors(candidates, sources, charts):
    """Report native integration and replica diagnostics independently of the source-counting errors."""
    moments = defaultdict(lambda: defaultdict(float))
    for candidate in candidates:
        idx = candidate["source"]
        source = sources[idx]
        key = (source["chart"], source["seed"])
        mass = float(candidate["mass_gev"])
        w = 1000 * float(source["weight_pb"]) * float(candidate["response_probability"])
        for lo, hi in WINDOWS:
            if lo <= mass < hi:
                moments[f"{lo}-{hi}"][key] += w
        if in_fit_peak(candidate):
            moments["fit-125"][key] += w
    windows = {}
    for window in [f"{lo}-{hi}" for lo, hi in WINDOWS] + ["fit-125"]:
        yields = moments[window]
        by_chart = defaultdict(list)
        normalization_2 = 0.0
        for c in charts:
            rate = yields.get((c["chart"], c["seed"]), 0.0)
            by_chart[c["chart"]].append(rate)
            if rate:
                normalization_2 += (
                    rate * float(c["integral_se_pb"]) / float(c["chart_integral_pb"])
                ) ** 2
        replicated = [vals for vals in by_chart.values() if len(vals) > 1]
        # Each stored replica contributes its own rate divided by the planned number of replicas.
        replica_variance = sum(len(r) * float(np.var(r, ddof=1)) for r in replicated)
        windows[window] = {
            "integration_normalization_se_fb": normalization_2**0.5,
            "replicable_chart_sum_fb": sum(sum(r) for r in replicated),
            "replicated_chart_scatter_se_fb": replica_variance**0.5,
            "replicated_chart_count": len(replicated),
        }
    return windows


def pilot_normalization(out, record, candidates, sources, charts):
    """Keep native showers and acceptances fixed and assign the archived pilot integral of each chart."""
    fresh = defaultdict(float)
    native_count = defaultdict(int)
    error2 = defaultdict(float)
    pilot = {}
    for c in charts:
        chart = c["chart"]
        fresh[chart] += float(c["weight_pb_sum"])
        native_count[chart] += int(c["events"])
        error2[chart] += (float(c["integral_se_pb"]) / int(c["replica_count"])) ** 2
        value = float(c["pilot_integral_pb"])
        if pilot.setdefault(chart, value) != value:
            raise ValueError(
                "Inconsistent archived pilot integral across chart replicas"
            )
    support = out / "chart-normalizations.csv"
    with support.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(
            [
                "chart",
                "native_cross_section_pb",
                "pilot_cross_section_pb",
                "native_integral_se_pb",
                "native_events",
            ]
        )
        for chart in sorted(pilot):
            writer.writerow(
                [
                    chart,
                    fresh[chart],
                    pilot[chart],
                    error2[chart] ** 0.5,
                    native_count[chart],
                ]
            )
    missing = {k: v for k, v in pilot.items() if v > 0 and fresh[k] <= 0}
    new = {k: v for k, v in fresh.items() if v > 0 and pilot[k] <= 0}
    info = {
        "pilot_positive_native_zero_pb": missing,
        "native_positive_pilot_zero_pb": new,
        "uncovered_pilot_pb": sum(missing.values()),
        "pilot_total_pb": sum(pilot.values()),
        "native_total_pb": sum(fresh.values()),
        "supported_pilot_pb": sum(v for k, v in pilot.items() if fresh[k] > 0),
        "chart_normalizations_sha256": sha(support),
    }
    select = out / "fit-sources.csv.gz"
    peak = defaultdict(float)
    with (
        compressed_text(select) as compact,
        tempfile.NamedTemporaryFile(mode="w+", dir=out, newline="") as temp,
    ):
        w = csv.writer(compact)
        w.writerow(
            [
                "source",
                "channel",
                "mass_gev",
                "response_probability",
                "chart",
                "seed",
                "replica",
                "weight_pb",
                "native_chart_pb",
                "pilot_chart_pb",
            ]
        )
        alt = csv.writer(temp)
        alt.writerow(
            [
                "source",
                "channel",
                "mass_gev",
                "generator_weight",
                "response_probability",
            ]
        )
        for row in sorted(candidates, key=lambda r: r["source"]):
            if not 100 <= float(row["mass_gev"]) < 170:
                continue
            idx = row["source"]
            source = sources[idx]
            chart = source["chart"]
            weight = float(source["weight_pb"])
            response = row["response_probability"]
            w.writerow(
                [
                    idx,
                    row["channel"],
                    row["mass_gev"],
                    response,
                    chart,
                    source["seed"],
                    source["replica"],
                    weight,
                    fresh[chart],
                    pilot[chart],
                ]
            )
            if pilot[chart] > 0:
                scaled = weight * pilot[chart] / fresh[chart]
                alt.writerow([idx, row["channel"], row["mass_gev"], scaled, response])
                if in_fit_peak(row):
                    peak[idx] += 1000 * scaled * float(response)
        temp.flush()
        projected = read_spectra(Path(temp.name), len(sources), 1000.0)
    generation = dict(record["generation"])
    record["source_audit"]["fit_sources_sha256"] = sha(select)
    generation["source_cross_section_pb"] = generation["cross_section_pb"]
    generation["cross_section_pb"] = info["supported_pilot_pb"]
    projected.update(
        generation=generation,
        shower=record["shower"],
        source_audit=record["source_audit"],
        pilot_normalization=info,
        fit_125={
            "candidate_sources": len(peak),
            "selected_fb": sum(peak.values()),
            "source_mc_se_fb": sum(x * x for x in peak.values()) ** 0.5,
        },
    )
    write_json(out / "projection-pilot-normalization.json", projected)
    record["pilot_normalization_support"] = info
    record["source_audit"]["pilot_projection_sha256"] = sha(
        out / "projection-pilot-normalization.json"
    )


def run(a):
    lhe = a.lhe.resolve()
    out = a.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    hard, init, lhe_weights = hard_inputs(lhe, a.name)
    fingerprints = [
        hashlib.sha256(row.astype("<f8").tobytes()).hexdigest() for row in hard
    ]
    np.savez_compressed(
        out / "hard-ids.npz", sha256=np.asarray(fingerprints, dtype="S64")
    )
    expected = len(hard)
    sigma = sum(float(r[0]) for r in init)
    relative = None
    weight_info = {}
    shower_lhe = lhe
    convention = "Equal positive native hard weights. Each source contributes the total cross section divided by the actual event count."
    if a.weights:
        opener = gzip.open if a.weights.suffix == ".gz" else open
        with opener(a.weights, "rt") as f:
            rows = list(csv.DictReader(f))
        sources = rows
        if [int(r["source"]) for r in rows] != list(range(expected)):
            raise ValueError("Missing or reordered native chart weights")
        pb = np.asarray([float(r["weight_pb"]) for r in rows])
        if not np.all(np.isfinite(pb)) or pb.sum() <= 0:
            raise ValueError(
                "The native chart ledger must have finite weights and a positive signed total"
            )
        np.testing.assert_allclose(pb.sum(), sigma, rtol=2e-6, atol=0)
        np.testing.assert_allclose(
            lhe_weights / lhe_weights.sum(), pb / pb.sum(), rtol=3e-6, atol=0
        )
        relative = pb / (pb.sum() / expected)
        sigma = float(pb.sum())
        release = json.loads((lhe.parent / "summary.json").read_text())
        if release["negative_event_count"] != int(np.sum(pb < 0)):
            raise ValueError(
                "Signed native source count differs from the generation receipt"
            )
        chart_file = lhe.parent / "charts.csv"
        with chart_file.open() as f:
            charts = list(csv.DictReader(f))
        for actual, key in (
            (lhe, "lhe_sha256"),
            (a.weights, "sources_sha256"),
            (chart_file, "charts_sha256"),
        ):
            if sha(actual) != release[key]:
                raise ValueError(f"Native release checksum mismatch for {actual}")
        if (
            release["events"] != expected
            or len({(r["chart"], r["seed"], r["native_event"]) for r in rows})
            != expected
        ):
            raise ValueError("Missing or repeated native chart event")
        by_replica = defaultdict(float)
        for r in rows:
            by_replica[(r["chart"], r["seed"])] += float(r["weight_pb"])
        for c in charts:
            np.testing.assert_allclose(
                by_replica.pop((c["chart"], c["seed"]), 0.0),
                float(c["weight_pb_sum"]),
                rtol=2e-8,
                atol=1e-50,
            )
        if by_replica:
            raise ValueError("Native source references an unknown chart/seed")
        convention = "The sum of the native stratified source contributions in pb is the production cross section. The shower uses a common weight. Each matched hard-event ID supplies its physical cross-section weight for the selection."
        weight_info = {
            "weight_table_sha256": sha(a.weights),
            "sampling": "native_stratified",
            "chart_table_sha256": sha(chart_file),
            "generation_summary": release,
            "weight_effective_events": float(1 / np.sum((pb / pb.sum()) ** 2)),
            "positive_weight_sources": int(np.sum(pb > 0)),
            "negative_weight_sources": int(np.sum(pb < 0)),
            "zero_weight_sources": int(np.sum(pb == 0)),
            "sum_negative_weight_pb": float(pb[pb < 0].sum()),
            "weight_pb_range": [float(min(pb)), float(max(pb))],
        }
        shower_lhe = out / "transport.lhe.gz"
        transport(lhe, shower_lhe, common_weight=sigma)
    elif min(lhe_weights) <= 0 or not np.allclose(
        lhe_weights, lhe_weights[0], rtol=1e-10, atol=0
    ):
        raise ValueError(
            "Unequal native weights require the absolute-contribution source table"
        )
    lookup = cKDTree(hard[:, :, 1])
    seen = set()
    candidates = []
    observables = []
    attempts = []
    for attempt in range(4):
        if len(seen) == expected:
            break
        label = f"retry-{attempt}-" if attempt else ""
        seed = a.seed + attempt * 100003
        source = shower_lhe
        if attempt:
            source = out / (label + "hard.lhe.gz")
            transport(shower_lhe, source, set(range(expected)) - seen)
        root = (
            a.root
            if attempt == 0 and a.root
            else out / (label + "shower") / "events" / "signal.root"
        )
        chunks = []
        chained = False
        workers = a.workers or (
            min(20, (expected + 4999) // 5000) if a.weights and expected > 16000 else 1
        )
        if attempt == 0 and workers > 1 and not a.root:
            chained = a.chain or expected >= 180000
            chunks, peak_workers = shower_chunks(
                a, source, out, seed, expected, min(workers, expected), chained
            )
        else:
            shower(a, source, root, seed)
        if chained:
            indices, delta = [], 0.0
            for c in chunks:
                ids, residual = identify(
                    out / c["shard"] / "shower/events/signal.root", hard, lookup
                )
                indices.extend(ids)
                delta = max(delta, residual)
        else:
            indices, delta = identify(root, hard, lookup)
        offset = 0
        for chunk in chunks:
            nxt = offset + chunk["root_entries"]
            if any(
                not chunk["source_first"] <= i < chunk["source_stop"]
                for i in indices[offset:nxt]
            ):
                raise ValueError(
                    f"An event in {chunk['shard']} came from a different hard-event block"
                )
            offset = nxt
        permitted = set(range(expected)) - seen
        if any(i not in permitted for i in indices):
            raise ValueError("Shower read an event outside its supplied LHE file")
        accepted = {}
        for i, idx in enumerate(indices):
            if idx not in seen:
                seen.add(idx)
                accepted[i] = idx
        gem = out / (label + "gem-entries.csv")
        result = json.loads(
            subprocess.check_output(
                [str(a.gem.resolve()), str(root), str(seed + 1), str(gem)],
                text=True,
                cwd=out if chained else None,
            )
        )
        if result["entries"] != len(indices):
            raise ValueError(
                "GEM input count differs from the native hard event stream"
            )
        candidates.extend(csv_rows(gem, accepted, relative))
        obs = out / (label + "observables-entries.csv")
        subprocess.run(
            [
                str(a.observables.resolve()),
                str(root),
                str(seed + 1),
                str(gem),
                str(obs),
            ],
            check=True,
            cwd=out if chained else None,
        )
        observables.extend(csv_rows(obs, accepted, relative))
        attempts.append(
            {
                "attempt": attempt,
                "seed": seed,
                "lhe_entries": len(permitted),
                "root_entries": len(indices),
                "first_visits": len(accepted),
                "repeats": len(indices) - len(accepted),
                "largest_abs_hard_vector_difference_gev": delta,
                "root_sha256": sha(root),
                "shower_input_sha256": sha(source),
            }
        )
        if chunks:
            attempts[-1]["shards"] = chunks
            attempts[-1]["initial_worker_limit"] = workers
            attempts[-1]["maximum_dispatched_workers"] = peak_workers
            attempts[-1]["root_representation"] = (
                "ordered_relative_TChain" if chained else "merged_TTree"
            )
        np.savez_compressed(
            out / (label + "source-map.npz"),
            input_index=np.asarray(indices, dtype=int),
            first_visit=np.isin(np.arange(len(indices)), list(accepted)),
        )
    if len(seen) != expected:
        raise ValueError(
            f"Unrecovered hard events: {sorted(set(range(expected)) - seen)}"
        )
    for file, rows, header in (
        (
            "gem.csv",
            candidates,
            "source,channel,mass_gev,generator_weight,response_probability",
        ),
        (
            "observables.csv",
            observables,
            "source,channel,mass_gev,generator_weight,response_probability,z2_gev,softest_pt_gev",
        ),
    ):
        with (out / file).open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=header.split(","))
            w.writeheader()
            w.writerows(sorted(rows, key=lambda r: r["source"]))

    def scan_rows(rows):
        return sorted(
            (
                r["source"],
                r["channel"],
                r["mass_gev"],
                r["generator_weight"],
                r["response_probability"],
            )
            for r in rows
            if 110 <= float(r["mass_gev"]) < 160
        )

    if scan_rows(candidates) != scan_rows(observables):
        raise ValueError("Mass and selected-observable source image differ")
    record = read_spectra(out / "gem.csv", expected, 1000 * sigma / expected)
    peak_sources = defaultdict(float)
    for r in candidates:
        if in_fit_peak(r):
            peak_sources[r["source"]] += (
                (1000 * sigma / expected)
                * float(r["generator_weight"])
                * float(r["response_probability"])
            )
    record["fit_125"] = {
        "candidate_sources": len(peak_sources),
        "selected_fb": sum(peak_sources.values()),
        "source_mc_se_fb": sum(v * v for v in peak_sources.values()) ** 0.5,
    }
    if a.weights:
        record["chart_uncertainty_diagnostics"] = chart_errors(
            candidates, sources, charts
        )
    record.update(
        generation=dict(
            name=a.name,
            generated=expected,
            source_sha256=sha(lhe),
            cross_section_pb=sigma,
            init_process_rows=init,
            source_ids_sha256=sha(out / "hard-ids.npz"),
            **weight_info,
        ),
        shower={"source_sha256": sha(lhe), "root_sha256": attempts[0]["root_sha256"]},
        source_audit={
            "unique_hard_events": expected,
            "unique_matched_events": len(seen),
            "native_weight_convention": convention,
            "template_sha256": sha(a.template),
            "shower_driver_sha256": sha(a.shower),
            "gem_binary_sha256": sha(a.gem),
            "observables_binary_sha256": sha(a.observables),
            "attempts": attempts,
            "gem_sha256": sha(out / "gem.csv"),
            "observables_sha256": sha(out / "observables.csv"),
        },
    )
    if a.weights:
        pilot_normalization(out, record, candidates, sources, charts)
    write_json(out / "projection.json", record)
    print(a.name, expected, record["windows"], flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("lhe", "output", "template", "shower", "gem", "observables"):
        p.add_argument(name, type=Path)
    p.add_argument(
        "--name", choices=("ew4ljj_4e", "ew4ljj_4mu", "ew4ljj_mixed"), required=True
    )
    p.add_argument("--seed", type=int, required=True)
    p.add_argument(
        "--chain",
        action="store_true",
        help="Use a portable TChain for parallel showers. This is automatic above 180,000 events per flavour.",
    )
    p.add_argument(
        "--workers",
        type=int,
        help="Fixed number of parallel first-shower chunks. The default allocates up to 20 workers per flavour, and permits 40 once the other flavour has showered.",
    )
    p.add_argument(
        "--weights",
        type=Path,
        help="Ordered source and weight_pb columns for native stratified events",
    )
    p.add_argument(
        "--root",
        type=Path,
        help="First native shower of this exact LHE file, if already generated",
    )
    run(p.parse_args())
