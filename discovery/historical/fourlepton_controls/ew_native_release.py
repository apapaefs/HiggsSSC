"""Publish signed native MadEvent chart events with their physical per-event rates.

Usage: python ew_native_release.py GENERATION_ROOT RELEASE_ROOT [--flavour 4e|4mu].
For a detector transport pilot only, --one-replica CHART:REPLICA writes a partial
file in a separately named directory. All normal releases require the complete plan.
"""

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import random
import re
import shutil
import statistics
import tempfile
from collections import defaultdict
from contextlib import contextmanager
from pathlib import Path


@contextmanager
def gzip_text(path, level):
    # Fix the header timestamp so repackaging the same charts reproduces the bytes.
    with (
        path.open("wb") as raw,
        gzip.GzipFile(
            filename="", mode="wb", fileobj=raw, compresslevel=level, mtime=0
        ) as compressed,
        io.TextIOWrapper(compressed, encoding="ascii", newline="") as text,
    ):
        yield text


def events(path):
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.strip() != "<event>":
                continue
            head = next(f).split()
            body = []
            for record in f:
                if record.strip() == "</event>":
                    break
                body.append(record)
            else:
                raise ValueError(f"Truncated event in {path}")
            if len(body) < int(head[0]):
                raise ValueError(f"Truncated particles in {path}")
            yield head, body


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def native_event_digest(path):
    # Re-running the same MC seed can give gzip files with different timestamps.
    with gzip.open(path, "rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def effective_count(weights):
    squared = math.fsum(w * w for w in weights)
    return math.fsum(weights) ** 2 / squared if squared else 0.0


def ew_event(body, nup, flavour):
    rows = [line.split() for line in body[:nup]]
    stable = [r for r in rows if r[1] == "1"]
    incoming = [r for r in rows if r[1] == "-1"]
    leptons = [r for r in stable if abs(int(r[0])) in (11, 13)]
    expected = 11 if flavour == "4e" else 13
    if len(stable) != 6 or sorted(int(r[0]) for r in leptons) != [
        -expected,
        -expected,
        expected,
        expected,
    ]:
        raise ValueError(
            "Unexpected stable species in the native six-body matrix element"
        )
    if len(incoming) != 2:
        raise ValueError("Missing incoming partons in native continuum record")
    outgoing_vectors = [tuple(float(r[i]) for i in (6, 7, 8, 9)) for r in stable]
    incoming_total = [math.fsum(float(r[i]) for r in incoming) for i in (6, 7, 8, 9)]
    if not all(math.isfinite(x) for v in outgoing_vectors for x in v) or not all(
        map(math.isfinite, incoming_total)
    ):
        raise ValueError("Nonfinite native hard four-vector")
    tolerance = max(5e-6, 5e-8 * incoming_total[3])
    if any(
        abs(math.fsum(v[k] for v in outgoing_vectors) - incoming_total[k]) > tolerance
        for k in range(4)
    ):
        raise ValueError("The native incoming and outgoing hard four-momenta differ")
    summed = [math.fsum(float(r[i]) for r in leptons) for i in (6, 7, 8, 9)]
    mass = math.sqrt(max(0, summed[3] ** 2 - sum(p * p for p in summed[:3])))
    # Compare at the lower precision of the old MadGraph unweighted files.
    canonical = sorted(tuple(format(x, ".9e") for x in v) for v in outgoing_vectors)
    return mass, hashlib.sha256(repr(canonical).encode()).digest()


def publish(base, root, flavour, one_replica):
    plan = [
        x
        for x in json.loads((base / "plan.json").read_text())
        if x["flavour"] == flavour
    ]
    n_charts = len({r["chart"] for r in plan})
    if n_charts != 876:
        raise ValueError(f"Expected 876 inclusive EW charts, got {n_charts}")
    if one_replica:
        chart, rep = one_replica.split(":")
        plan = [x for x in plan if x["chart"] == chart and x["replica"] == int(rep)]
        if len(plan) != 1:
            raise ValueError("Missing test replica")
    records = []
    rng = set()
    by_chart = defaultdict(list)
    for job in sorted(plan, key=lambda j: (float(j["chart"]), j["replica"])):
        path = (
            base
            / flavour
            / "SubProcesses"
            / Path(job["pdir"]).name
            / f"G{job['chart']}-r{job['replica']}"
        )
        rec = json.loads((path / "complete.json").read_text())
        if any(rec[k] != job[k] for k in job):
            raise ValueError(f"Job metadata mismatch in {path}")
        indices = re.search(
            r"Ranmar initialization seeds\s+(\d+)\s+(\d+)",
            (path / "native.log").read_text(),
        )
        # Some identically vanishing charts return before their first random draw.
        rng_key = tuple(map(int, indices.groups())) if indices else None
        if rng_key in rng or (rng_key is None and rec["events"]):
            raise ValueError(f"Missing or reused RNG initialization in {path}")
        if rng_key is not None:
            rng.add(rng_key)
        rec["rng"] = rng_key
        rec["dir"] = path
        records.append(rec)
        by_chart[job["chart"]].append(rec)
    if not one_replica and any(len(rs) != rs[0]["copies"] for rs in by_chart.values()):
        raise ValueError("Chart replica coverage incomplete")
    n = sum(r["events"] for r in records)
    xs = math.fsum(r["xsec_pb"] / len(by_chart[r["chart"]]) for r in records)
    se = math.sqrt(
        math.fsum((r["err_pb"] / len(by_chart[r["chart"]])) ** 2 for r in records)
    )
    # The generated LO cells have independent integration errors. Check the
    # correlated column explicitly so a different generator cannot silently
    # inherit this uncertainty model.
    for record in records:
        first = (record["dir"] / "results.dat").read_text().splitlines()[0].split()
        # MadEvent dsample.f::none_pass writes an empty LHE and the sentinel
        # (axsec, calls, stored, iterations, nunwgt, xsec) = (0,0,0,0,1,0).
        empty_chart_sentinel = (
            record["events"] == 0
            and int(first[6]) == 1
            and all(float(first[i]) == 0 for i in (0, 3, 4, 5, 9))
        )
        if int(first[6]) != record["events"] and not empty_chart_sentinel:
            raise ValueError(
                f"Native results count differs from archived event pool: {record['dir']}"
            )
        if float(first[2]) != 0:
            raise ValueError(
                f"Correlated native-error column requires a separate combination: {record['dir']}"
            )
    conservative_variance = 0
    for replicas in by_chart.values():
        count = len(replicas)
        native_var = sum(row["err_pb"] ** 2 for row in replicas) / count**2
        observed_var = (
            statistics.variance(row["xsec_pb"] for row in replicas) / count
            if count > 1
            else 0
        )
        conservative_variance += max(native_var, observed_var)
    target = root / flavour
    target.mkdir(parents=True, exist_ok=True)
    policy = base / "storage-policy.json"
    if policy.exists():
        shutil.copyfile(policy, target / "storage-policy.json")
    pairs = [
        json.loads((r["dir"] / "verified.json").read_text())
        for r in records
        if (r["dir"] / "verified.json").exists()
    ]
    settings = (
        json.loads(policy.read_text())
        if policy.exists()
        else {"tail": 0.01, "replay": []}
    )
    expected_pairs = {tuple(x) for x in settings["replay"]} & {
        (flavour, r["chart"], r["replica"]) for r in records
    }
    verified_pairs = {(flavour, r["chart"], r["replica"]) for r in pairs}
    if expected_pairs != verified_pairs and not one_replica:
        raise ValueError(
            "Final release requires every frozen same-seed storage replay to pass"
        )
    storage_tail = (
        settings["tail"]
        if expected_pairs == verified_pairs
        else settings["previous_tail"]
    )
    if pairs:
        with (target / "storage-pairs.csv").open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=sorted(pairs[0]))
            writer.writeheader()
            writer.writerows(pairs)
    charts = target / "charts.csv"
    sources = target / "sources.csv.gz"
    out = target / "events.lhe.gz"
    seen = set()
    sums = {key: [] for key in ("inclusive", "116_134", "120_130", "124_126")}
    chart_weights = defaultdict(list)
    chart_window_weights = defaultdict(list)
    n_events = 0
    native_max = 0
    negative = 0
    # Build each block exactly once. The final <init> needs the largest event weight.
    intermediate = target / "native-body.partial.gz"
    with (
        gzip.open(intermediate, "wt", compresslevel=1) as bodyfile,
        gzip_text(sources, 6) as side,
        charts.open("w", newline="") as rates,
    ):
        sw = csv.writer(side)
        sw.writerow(
            [
                "source",
                "chart",
                "seed",
                "replica",
                "native_event",
                "weight_pb",
                "native_weight_pb",
            ]
        )
        cw = csv.writer(rates)
        cw.writerow(
            [
                "chart",
                "seed",
                "ranmar_ij",
                "ranmar_kl",
                "replica",
                "replica_count",
                "points_initial",
                "warm_grid",
                "events",
                "chart_integral_pb",
                "integral_se_pb",
                "weight_pb_sum",
                "pilot_integral_pb",
                "native_lhe_uncompressed_sha256",
            ]
        )
        for r in records:
            native = r["dir"] / "events.lhe.gz"
            label = f"{Path(r['pdir']).name}/G{r['chart']}"
            copies = len(by_chart[r["chart"]])
            weights = (
                [float(h[2]) for h, _ in events(native)] if native.exists() else []
            )
            if len(weights) != r["events"] or (not weights and r["xsec_pb"] != 0):
                raise ValueError(
                    f"Native event count or normalization mismatch at {native}"
                )
            total = math.fsum(weights)
            actual = r["xsec_pb"] / copies
            if weights and (not total or r["xsec_pb"] / total <= 0):
                raise ValueError(f"Inconsistent signed central weight in {native}")
            cw.writerow(
                [
                    label,
                    r["seed"],
                    *(r["rng"] or ("", "")),
                    r["replica"],
                    copies,
                    r["points"],
                    r["grid"],
                    len(weights),
                    r["xsec_pb"],
                    r["err_pb"],
                    actual,
                    r["pilot_pb"],
                    native_event_digest(native) if native.exists() else "",
                ]
            )
            for idx, (head, body) in enumerate(events(native) if weights else ()):
                raw = weights[idx]
                weight = raw / total * actual
                mass, key = ew_event(body, int(head[0]), flavour)
                if key in seen:
                    raise ValueError(f"Duplicate final-state hard momenta in {native}")
                seen.add(key)
                sw.writerow(
                    [
                        n_events,
                        label,
                        r["seed"],
                        r["replica"],
                        idx,
                        format(weight, ".16e"),
                        raw,
                    ]
                )
                n_events += 1
                head[2] = format(n * weight, ".16e")
                bodyfile.write(
                    "<event>\n" + " ".join(head) + "\n" + "".join(body) + "</event>\n"
                )
                native_max = max(native_max, abs(n * weight))
                negative += int(weight < 0)
                chart_weights[r["chart"]].append(weight)
                if 120 <= mass < 130:
                    chart_window_weights[r["chart"]].append(weight)
                for name, passed in [
                    ("inclusive", True),
                    ("116_134", 116 <= mass < 134),
                    ("120_130", 120 <= mass < 130),
                    ("124_126", 124 <= mass < 126),
                ]:
                    if passed:
                        sums[name].append(weight)
    if n_events != n or not math.isclose(
        math.fsum(sums["inclusive"]), xs, rel_tol=1e-10
    ):
        raise ValueError("Released weights do not reproduce inclusive chart integral")
    process_directory = Path(records[0]["source"]).parents[1]
    cards = {}
    for name in ("run_card.dat", "param_card.dat", "proc_card_mg5.dat"):
        shutil.copyfile(process_directory / "Cards" / name, target / name)
        cards[name] = sha(target / name)
    ref = process_directory / "Events/pilot/unweighted_events.lhe.gz"
    with gzip.open(ref, "rt") as f:
        for line in f:
            if line.strip() == "<init>":
                beam = next(f).split()
                break
        else:
            raise ValueError("Original native LHE init block not found")
    beam[-2] = "-4"
    with (
        gzip_text(out, 3) as f,
        gzip.open(intermediate, "rt") as saved,
    ):
        scope = (
            "Single-replica detector transport test"
            if one_replica
            else "Complete LO EW MadEvent chart generation"
        )
        f.write('<LesHouchesEvents version="3.0">\n<header>\n')
        f.write(
            f"<!-- {scope}. XWGTUP = number of events times signed physical contribution in pb. See sources.csv.gz and charts.csv. -->\n</header>\n<init>\n"
        )
        f.write(
            " ".join(beam) + f"\n{xs:.16e} {se:.16e} {native_max:.16e} 1\n</init>\n"
        )
        shutil.copyfileobj(saved, f)
        f.write("</LesHouchesEvents>\n")
    intermediate.unlink()
    check = math.fsum(float(h[2]) for h, b in events(out)) / n
    if not math.isclose(xs, check, rel_tol=1e-10):
        raise ValueError("LHE average normalization audit failed")
    weights = sums["inclusive"]
    maximum = max(map(abs, weights))
    rejection_seed = {"4e": 72001, "4mu": 72002}[flavour]
    generator = random.Random(rejection_seed)
    # A single independent Bernoulli draw per source event. No weight truncation,
    # event duplication, quota, or redraw for a preferred outcome.
    selected = [
        i for i, w in enumerate(weights) if generator.random() < abs(w) / maximum
    ]
    selected_file = target / "unweighted-indices.csv.gz"
    with gzip_text(selected_file, 6) as f:
        table = csv.writer(f)
        table.writerow(["source", "signed_weight_pb"])
        table.writerows((i, math.copysign(maximum, weights[i])) for i in selected)
    windows = {
        tag: {
            "count": len(w),
            "sum_weight_pb": math.fsum(w),
            "effective_count": effective_count(w),
        }
        for tag, w in sums.items()
    }
    zero = [
        (k, rs[0]["pilot_pb"])
        for k, rs in by_chart.items()
        if not any(r["events"] for r in rs)
    ]
    pilot = sum(rs[0]["pilot_pb"] for rs in by_chart.values())
    lost = sum(x for _, x in zero)
    totals = target / "chart-totals.csv"
    with totals.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(
            [
                "chart",
                "replicas",
                "physical_events",
                "cross_section_pb",
                "native_se_pb",
                "replica_scatter_se_pb",
                "effective_events",
                "events_m120_130",
                "cross_section_m120_130_pb",
                "effective_events_m120_130",
                "sum_weight2_pb2",
                "pilot_cross_section_pb",
                "pilot_grid_available",
            ]
        )
        for chart, rows in by_chart.items():
            count = len(rows)
            cell_weights = chart_weights[chart]
            near = chart_window_weights[chart]
            icross = math.fsum(r["xsec_pb"] for r in rows) / count
            writer.writerow(
                [
                    f"{Path(rows[0]['pdir']).name}/G{chart}",
                    count,
                    len(cell_weights),
                    icross,
                    math.sqrt(math.fsum(r["err_pb"] ** 2 for r in rows)) / count,
                    statistics.stdev(r["xsec_pb"] for r in rows) / math.sqrt(count)
                    if count > 1
                    else "",
                    effective_count(cell_weights),
                    len(near),
                    math.fsum(near),
                    effective_count(near),
                    math.fsum(w * w for w in cell_weights),
                    rows[0]["pilot_pb"],
                    rows[0]["grid"],
                ]
            )
    report = {
        "flavour": flavour,
        "partial_detector_test": bool(one_replica),
        "disjoint_charts": len(by_chart),
        "replicas": len(records),
        "cross_section_pb": xs,
        "native_integration_se_pb": se,
        "native_or_empirical_replica_se_pb": math.sqrt(conservative_variance),
        "native_storage_tail": storage_tail,
        "verified_same_seed_replays": len(pairs),
        "events": n,
        "negative_event_count": negative,
        "without_replacement_rejection": {
            "seed": rejection_seed,
            "max_abs_weight_pb": maximum,
            "expected_count": math.fsum(abs(w) for w in weights) / maximum,
            "accepted_count": len(selected),
            "signed_rate_pb": math.fsum(
                math.copysign(maximum, weights[i]) for i in selected
            ),
            "source_indices_sha256": sha(selected_file),
        },
        "mass_gev": windows,
        "zero_event_charts": len(zero),
        "zero_event_charts_pilot_pb": lost,
        "zero_event_charts_pilot_fraction": lost / pilot if pilot else None,
        "pilot_total_pb": pilot,
        "per_event_convention": "XWGTUP=N*weight_pb. Signed contributions sum to pb. Replicas of each chart contribute equal fractions of their independently estimated cross sections. Every generated event is included.",
        "lhe_sha256": sha(out),
        "sources_sha256": sha(sources),
        "charts_sha256": sha(charts),
        "chart_totals_sha256": sha(totals),
        "card_sha256": cards,
    }
    (target / "summary.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report), flush=True)


def publish_atomically(base, root, flavour, one_replica):
    root.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="packing-", dir=root) as partial:
        stage = Path(partial)
        publish(base, stage, flavour, one_replica)
        final = root / flavour
        if final.exists():
            if (stage / flavour / "summary.json").read_bytes() != (
                final / "summary.json"
            ).read_bytes():
                raise ValueError(
                    f"An existing release differs in {final}; use a separate output root"
                )
        else:
            (stage / flavour).rename(final)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("generation", type=Path)
    p.add_argument("release", type=Path)
    p.add_argument("--flavour", choices=["4e", "4mu"])
    p.add_argument("--one-replica")
    a = p.parse_args()
    for f in [a.flavour] if a.flavour else ["4e", "4mu"]:
        publish_atomically(
            a.generation.resolve(), a.release.resolve(), f, a.one_replica
        )
