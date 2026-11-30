"""Compare the fixed-width non-Higgs EW amplitudes in two gauges with the same shower response."""

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import time

import numpy as np


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def matrix_library(flavour, gauge, mg5, work, cores):
    home = work / flavour
    home.mkdir(parents=True, exist_ok=True)
    build_area = home / (gauge.lower() + "-build")
    build_area.mkdir(exist_ok=True)
    lib = home / gauge.lower()
    card = home / (gauge.lower() + ".mg5")
    leptons = {"4e": "e+ e- e+ e-", "mixed": "e+ e- mu+ mu-"}[flavour]
    card.write_text(
        "\n".join(
            [
                "set automatic_html_opening False --no_save",
                f"set gauge {gauge} --no_save",
                "import model sm",
                "define p = u u~ c c~ d d~ s s~",
                "define j = p",
                f"generate p p > {leptons} j j / h QCD=0",
                f"output standalone_rw {lib} --prefix=int --prefixf2py=1 -f",
            ]
        )
        + "\n"
    )
    if not (lib / "Cards/proc_card_mg5.dat").is_file():
        with (home / (gauge.lower() + "-export.log")).open("w") as logfile:
            subprocess.run(
                [sys.executable, str(mg5), str(card)],
                cwd=build_area,
                stdout=logfile,
                stderr=subprocess.STDOUT,
                check=True,
            )
    native = (lib / "Cards/proc_card_mg5.dat").read_text()
    if not re.search(rf"(?im)^set gauge {gauge}(?: --no_save)?\s*$", native):
        raise ValueError(f"Exported process failed the {gauge} gauge-card check")
    filename = "liball_2me." + ("dylib" if sys.platform == "darwin" else "so")
    if not (lib / "SubProcesses" / filename).is_file():
        with (home / (gauge.lower() + "-compile.log")).open("w") as logfile:
            subprocess.run(
                ["make", "-j", str(cores), filename],
                cwd=lib / "SubProcesses",
                stdout=logfile,
                stderr=subprocess.STDOUT,
                check=True,
            )
    return lib / "SubProcesses"


def subset(src, dest, accepted):
    ids = []
    with gzip.open(src, "rt") as incoming, gzip.open(dest, "wt") as out:
        n = -1
        inside = False
        for line in incoming:
            if line.strip() == "<event>":
                n += 1
                inside = True
                if n in accepted:
                    ids.append(n)
            if not inside or n in accepted:
                out.write(line)
            if line.strip() == "</event>":
                inside = False
    if set(ids) != accepted:
        raise ValueError(f"Some physical source IDs are missing in {src}")
    return ids


def compare_job(job, chosen, a, libraries):
    src = a.proposals / job
    hard = src / "unweighted_events.lhe.gz"
    card = src / "param_card.dat"
    provenance = dict(
        proposal=job,
        lhe_sha256=sha(hard),
        parameter_card_sha256=sha(card),
        selected_sources=len(chosen),
    )
    if not chosen:
        return {}, provenance
    target = a.work / "selected"
    target.mkdir(exist_ok=True)
    packet = target / (job + ".lhe.gz")
    ids = subset(hard, packet, chosen)
    values = []
    for gauge in ("unitary", "Feynman"):
        output = target / (job + "-" + gauge + ".npz")
        lib = libraries[job.split("-")[0], gauge]
        with (target / (job + "-" + gauge + ".log")).open("w") as log:
            subprocess.run(
                [
                    sys.executable,
                    str(a.matrix_script),
                    str(lib),
                    str(packet),
                    str(card),
                    str(output),
                ],
                cwd=target,
                check=True,
                stdout=log,
                stderr=subprocess.STDOUT,
            )
        with np.load(output) as data:
            values.append(data["matrix_squared"])
    return {(job, j): float(x) for j, x in zip(ids, values[1] / values[0])}, provenance


def project(mass, meta, fixed, indices, ratios):
    factors = {
        q["case"]: q["normalization_weight"]
        for r in fixed["prompt_samples"]
        if "importance_strata" in r
        for q in r["importance_strata"]
    }
    projections = {}
    for lo, hi in [(120, 130), (110, 160), (100, 170)]:
        key = f"{lo}-{hi}"
        rows = mass[(mass["mass"] >= lo) & (mass["mass"] < hi)]
        relative = np.array(
            [ratios[indices[c], int(i)] for c, i in zip(rows["case"], rows["source"])]
        )
        weights = rows["rate_fb"] * np.array(
            [factors[meta[c]["case"]] for c in rows["case"]]
        )
        unitary = float(weights.sum())
        if key in ("120-130", "110-160"):
            original = fixed["both_hard_jets_pt_thresholds_gev"]["all_ew"][key]["10"][
                "selected_fb"
            ]
            np.testing.assert_allclose(unitary, original, rtol=1e-13, atol=0)
        feynman = float((relative * weights).sum())
        cells = defaultdict(lambda: defaultdict(lambda: np.zeros(2)))
        for case, source, flavour, mass_gev, weight, ratio in zip(
            rows["case"],
            rows["source"],
            rows["flavour"],
            rows["mass"],
            weights,
            relative,
        ):
            cell = int(flavour), int(2 * (mass_gev - 100))
            cells[cell][indices[case], int(source)] += weight * np.array(
                [1.0, ratio - 1]
            )
        changes = []
        for (flavour, cell), grouped in cells.items():
            src = np.asarray(list(grouped.values()))
            delta = float(src[:, 1].sum())
            err = float(np.linalg.norm(src[:, 0]))
            if err:
                changes.append(
                    dict(
                        flavour=fixed["flavours"][flavour],
                        bin_lower_gev=100 + cell / 2,
                        change_fb=delta,
                        change_over_source_mc_se=delta / err,
                    )
                )
        projections[key] = dict(
            unitary_fb=unitary,
            feynman_fb=feynman,
            fractional_change=feynman / unitary - 1,
            largest_absolute_bin_change=max(changes, key=lambda v: abs(v["change_fb"])),
            largest_change_over_bin_source_mc_se=max(
                changes, key=lambda v: abs(v["change_over_source_mc_se"])
            ),
            largest_abs_source_relative_change=float(max(abs(relative - 1))),
        )
    return projections


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mg5", type=Path, required=True)
    p.add_argument(
        "--proposals",
        type=Path,
        required=True,
        help="weighted-ew/proposals directory from the Timur release",
    )
    p.add_argument(
        "--controls",
        type=Path,
        required=True,
        help="discovery/historical/fourlepton_controls in the checkout",
    )
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--jobs", type=int, default=3)
    p.add_argument("--cores-per-build", type=int, default=2)
    a = p.parse_args()
    a.mg5, a.proposals, a.controls, a.work = [
        f.resolve() for f in (a.mg5, a.proposals, a.controls, a.work)
    ]
    a.work.mkdir(exist_ok=True, parents=True)
    a.matrix_script = a.controls / "ew_matrix.py"
    packet = a.controls / "importance-candidates.npz"
    spectra = a.controls / "spectra-importance.json"
    with np.load(packet) as f:
        meta = json.loads(str(f["metadata"]))
        mass = f["mass"]
    fixed = json.loads(spectra.read_text())
    indices = {i: m["normalization"]["id"] for i, m in enumerate(meta)}
    sources = defaultdict(set)
    for i, m in enumerate(meta):
        sources[indices[i]].update(mass[mass["case"] == i]["source"].tolist())
    start = time.monotonic()
    keys = [(f, g) for f in ("mixed", "4e") for g in ("unitary", "Feynman")]
    with ThreadPoolExecutor(max_workers=2) as ex:
        libraries = dict(
            zip(
                keys,
                ex.map(
                    lambda k: matrix_library(*k, a.mg5, a.work, a.cores_per_build), keys
                ),
            )
        )
    build_s = time.monotonic() - start
    with ThreadPoolExecutor(max_workers=a.jobs) as ex:
        pieces = list(
            ex.map(lambda j: compare_job(j, sources[j], a, libraries), sorted(sources))
        )
    ratios = {k: v for result, _ in pieces for k, v in result.items()}
    windows = project(mass, meta, fixed, indices, ratios)
    values = np.array(list(ratios.values()))
    result = dict(
        model="Full non-Higgs QCD=0 MadGraph Standard Model EW continuum with light quarks. Both gauges use the native fixed-width cards.",
        definition="Feynman-to-unitary ratios of spin- and colour-summed squared amplitudes on the same hard sources. Weights use unchanged detector response, event signs, source IDs, hard rates and primary proposal fractions.",
        input_sha256={
            "packet": sha(packet),
            "spectra": sha(spectra),
            "matrix_evaluator": sha(a.matrix_script),
        },
        proposals=[q for _, q in pieces],
        selected_sources=len(ratios),
        mass_rows=len(mass),
        windows=windows,
        percentile_abs_source_change={
            str(q): float(np.percentile(abs(values - 1), q))
            for q in (50, 68, 95, 99, 100)
        },
        highest_changes=sorted(
            [dict(proposal=j, source=s, ratio=v) for (j, s), v in ratios.items()],
            key=lambda x: -abs(x["ratio"] - 1),
        )[:5],
        dominant_157gev=dict(
            proposal="4e-135-160-303", source=1211, ratio=ratios["4e-135-160-303", 1211]
        ),
        build_seconds=build_s,
        total_seconds=time.monotonic() - start,
    )
    a.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(result["windows"], flush=True)


if __name__ == "__main__":
    main()
