"""Measure the loose 116–134 GeV continuum cross section from native MadGraph events."""

import argparse
import csv
import gzip
import hashlib
import json
import math
import statistics
from collections import defaultdict
from pathlib import Path

import numpy as np
from check_ew_events import mass
from ew_matrix import particles

FLAVOURS = {(11, 11, 11, 11): "4e", (11, 11, 13, 13): "mixed", (13, 13, 13, 13): "4mu"}


def loose_window(ids, momenta):
    if not 116 <= mass(momenta) < 134:
        return False
    for _, px, py, pz in momenta:
        pt = math.hypot(px, py)
        if pt <= 6 or abs(math.asinh(pz / pt)) >= 3:
            return False
    for i, j, k, l in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)):
        if ids[i] == -ids[j] and ids[k] == -ids[l]:
            low, high = sorted(
                (mass((momenta[i], momenta[j])), mass((momenta[k], momenta[l])))
            )
            if low > 6 and 60 < high < 110:
                return True
    return False


def hard_rate(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as stream:
        for line in stream:
            if line.strip() == "<init>":
                beam = next(stream).split()
                if (
                    tuple(map(float, beam[:4])) != (2212, 2212, 20000, 20000)
                    or int(beam[-1]) != 1
                ):
                    raise ValueError(
                        f"Unexpected collider or subprocess header in {path}"
                    )
                process = next(stream).split()
                return 1000 * float(process[0]), 1000 * float(process[1])
    raise ValueError(f"Missing cross section in {path}")


def check_chart_rates(rows, weights, passed, charts):
    """Test every replica's normalization, and change the normalization to the old inclusive pilot."""
    entries = defaultdict(list)
    for row, weight, accepted in zip(rows, weights, passed, strict=True):
        entries[(row["chart"], int(row["replica"]))].append((weight, accepted))
    replicas = defaultdict(list)
    pilot_selected, error_squared = 0.0, 0.0
    with charts.open() as stream:
        for row in csv.DictReader(stream):
            label, rep = row["chart"], int(row["replica"])
            events = entries.pop((label, rep), [])
            if len(events) != int(row["events"]):
                raise ValueError(f"Wrong event count in {label}, replica {rep}")
            part = math.fsum(w for w, _ in events)
            expected = (
                1000 * float(row["chart_integral_pb"]) / int(row["replica_count"])
            )
            if not math.isclose(part, expected, rel_tol=2e-11, abs_tol=1e-22):
                raise ValueError(f"Wrong weight sum in {label}, replica {rep}")
            selected = math.fsum(w for w, accept in events if accept)
            replicas[label].append(selected * int(row["replica_count"]))
            efficiency = selected / part if part else 0.0
            pilot_selected += (
                1000
                * float(row["pilot_integral_pb"])
                * efficiency
                / int(row["replica_count"])
            )
            error_squared += (
                1000
                * float(row["integral_se_pb"])
                * efficiency
                / int(row["replica_count"])
            ) ** 2
    if entries or len(replicas) != 876:
        raise ValueError(
            "Incomplete correspondence between event sources and 876 native phase-space charts"
        )
    return {
        "charts": len(replicas),
        "pilot_normalized_selected_fb": pilot_selected,
        "selected_integral_se_fb": math.sqrt(error_squared),
        "repeated_chart_selected_se_fb": math.sqrt(
            sum(
                statistics.variance(v) / len(v) for v in replicas.values() if len(v) > 1
            )
        ),
    }


def measure(path, seen, sources=None):
    sigma, integration_error = hard_rate(path)
    if (
        sigma <= 0
        or integration_error < 0
        or not math.isfinite(sigma + integration_error)
    ):
        raise ValueError(f"Invalid inclusive rate in {path}")
    weights, selected = [], []
    flavours = set()
    for ids, status, vectors, weight, _ in particles(path):
        if (
            (status == 1).sum() != 6
            or not np.isfinite(vectors).all()
            or not math.isfinite(weight)
        ):
            raise ValueError(f"Invalid native hard event in {path}")
        leptons = (status == 1) & np.isin(abs(ids), (11, 13))
        flav = FLAVOURS[tuple(sorted(abs(ids[leptons])))]
        flavours.add(flav)
        # Identical momenta also catch reuse of a hard event under a lepton relabelling.
        ordered = np.array(sorted(map(tuple, vectors[status == 1])), dtype="<f8")
        key = hashlib.sha256(ordered.tobytes()).digest()
        if key in seen:
            raise ValueError(f"Repeated hard event in {path}")
        seen.add(key)
        weights.append(weight)
        selected.append(loose_window(ids[leptons], vectors[leptons]))
    if len(flavours) != 1 or len(weights) < 2 or sum(weights) == 0:
        raise ValueError(f"Expected an independent single-flavour sample in {path}")
    w = np.asarray(weights)
    passed = np.asarray(selected, dtype=bool)
    efficiency = w[passed].sum() / w.sum()
    # Sample variance of the numerator minus efficiency times the denominator.
    stat = (
        sigma
        * np.linalg.norm(w * (passed - efficiency))
        / abs(w.sum())
        * math.sqrt(len(w) / (len(w) - 1))
    )
    result = {
        "flavour": flavours.pop(),
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "events": len(w),
        "passing": int(passed.sum()),
        "negative_weights": int((w < 0).sum()),
        "hard_fb": sigma,
        "hard_integral_se_fb": integration_error,
        "selected_fb": sigma * efficiency,
        "source_mc_se_fb": stat,
        "selected_integral_se_fb": abs(efficiency) * integration_error,
    }
    if sources:
        with gzip.open(sources, "rt") as stream:
            rows = list(csv.DictReader(stream))
        if [int(row["source"]) for row in rows] != list(range(len(w))):
            raise ValueError(f"Source indices do not cover the hard events in {path}")
        weights_fb = 1000 * np.array([float(row["weight_pb"]) for row in rows])
        np.testing.assert_allclose(1000 * w / len(w), weights_fb, rtol=3e-6, atol=0)
        np.testing.assert_allclose(weights_fb.sum(), sigma, rtol=3e-6, atol=0)
        selected_weights = weights_fb[passed]
        sumw2 = float(selected_weights @ selected_weights)
        result.update(
            selected_fb=float(selected_weights.sum()),
            source_mc_se_fb=math.sqrt(sumw2),
            source_error_convention="Square root of the sum of squared signed source contributions",
            inclusive_effective_events=float(sigma**2 / (weights_fb @ weights_fb)),
            selected_effective_events=float(selected_weights.sum() ** 2 / sumw2)
            if sumw2
            else 0.0,
            source_sha256=hashlib.sha256(sources.read_bytes()).hexdigest(),
        )
        result.update(
            check_chart_rates(rows, weights_fb, passed, sources.parent / "charts.csv")
        )
    return result


def report(paths, campaign=None, reference=None):
    seen = set()
    shards = [measure(path, seen) for path in paths]
    if campaign:
        for flavour in ("4e", "4mu"):
            folder = campaign / flavour
            if not folder.is_dir():
                folder = campaign / ("ew4ljj_" + flavour) / "hard"
            measured = measure(
                folder / "events.lhe.gz", seen, folder / "sources.csv.gz"
            )
            if measured["flavour"] != flavour or any(
                r["flavour"] == flavour for r in shards
            ):
                raise ValueError(f"Wrong or repeated decay flavour in {folder}")
            shards.append(measured)
    groups = defaultdict(list)
    for shard in shards:
        groups[shard["flavour"]].append(shard)
    totals = {}
    for flavour, items in groups.items():
        count = sum(r["events"] for r in items)
        totals[flavour] = {
            "events": count,
            "passing": sum(r["passing"] for r in items),
            "selected_fb": sum(r["events"] * r["selected_fb"] for r in items) / count,
            "source_mc_se_fb": math.hypot(
                *(r["events"] * r["source_mc_se_fb"] for r in items)
            )
            / count,
        }
        if all("selected_integral_se_fb" in r for r in items):
            # Replicas can share integration grids. Treat their integral errors as correlated.
            totals[flavour]["selected_integral_se_fb"] = (
                sum(r["events"] * r["selected_integral_se_fb"] for r in items) / count
            )
    result = {
        "definition": "Hard 116 <= m4l < 134 GeV, pTl > 6 GeV, |eta_l| < 3, two OSSF pairs with min mass > 6 and max mass between 60 and 110 GeV",
        "shards": shards,
        "by_flavour": totals,
        "sum_over_listed_flavours_fb": sum(r["selected_fb"] for r in totals.values()),
        "source_mc_se_fb": math.hypot(*(r["source_mc_se_fb"] for r in totals.values())),
    }
    if "4e" in totals and "4mu" in totals:
        diff = totals["4e"]["selected_fb"] - totals["4mu"]["selected_fb"]
        error = math.hypot(
            totals["4e"]["source_mc_se_fb"], totals["4mu"]["source_mc_se_fb"]
        )
        result["same_flavour_universality"] = {
            "electron_minus_muon_fb": diff,
            "source_mc_se_fb": error,
            "difference_over_source_mc_se": diff / error if error else None,
        }
    if reference:
        old = json.loads(reference.read_text())["importance"]
        pairs = {name: (r, old["ew4ljj_" + name]) for name, r in totals.items()}
        weighted_total = {
            "selected_fb": sum(w["selected_fb"] for _, w in pairs.values()),
            "source_mc_se_fb": math.hypot(
                *(w["source_mc_se_fb"] for _, w in pairs.values())
            ),
        }
        pairs["sum"] = (
            {
                "selected_fb": result["sum_over_listed_flavours_fb"],
                "source_mc_se_fb": result["source_mc_se_fb"],
            },
            weighted_total,
        )
        comparison = {}
        for name, (new, weighted) in pairs.items():
            delta = new["selected_fb"] - weighted["selected_fb"]
            error = math.hypot(new["source_mc_se_fb"], weighted["source_mc_se_fb"])
            comparison[name] = {
                "direct_fb": new["selected_fb"],
                "importance_fb": weighted["selected_fb"],
                "difference_fb": delta,
                "difference_source_mc_se_fb": error,
                "direct_to_importance": new["selected_fb"] / weighted["selected_fb"],
                "difference_over_source_mc_se": delta / error,
            }
        result["importance_comparison"] = comparison
        result["reference_sha256"] = hashlib.sha256(reference.read_bytes()).hexdigest()
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "events", type=Path, nargs="*", help="Disjoint inclusive native LHE files"
    )
    parser.add_argument(
        "--campaign",
        type=Path,
        help="Native chart release containing the same-flavour event files and source weights",
    )
    parser.add_argument(
        "--reference",
        type=Path,
        help="Compare to importance rates in ew-truth-check.json",
    )
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not args.events and not args.campaign:
        parser.error("Supply an inclusive LHE file or a native chart release")
    args.output.write_text(
        json.dumps(
            report(args.events, args.campaign, args.reference),
            indent=2,
            allow_nan=False,
        )
        + "\n"
    )
