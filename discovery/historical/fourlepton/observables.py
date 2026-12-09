"""Project and audit the pre-mass-plot observables from the source-level GEM candidates."""

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np

OBS = {
    "z2_gev": np.arange(0.0, 101.0, 5.0),
    "softest_pt_gev": np.r_[np.arange(0.0, 101.0, 5.0), 150.0, 250.0, 1000.0],
}


def run_sample(task, exe, out):
    name, kind, root, selected, seed, scale = task
    stamp = hashlib.sha256(selected.read_bytes()).hexdigest()
    receipt = out / (name + ".json")
    if receipt.is_file():
        previous = json.loads(receipt.read_text())
        if (
            previous["candidate_sha256"] == stamp
            and previous.get("normalization_fb") == scale
        ):
            return previous
    output = out / (name + ".csv")
    subprocess.run(
        [str(exe), str(root), str(seed), str(selected), str(output)], check=True
    )

    result = project_candidates(name, kind, selected, output, scale)
    receipt.write_text(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")
    return result


def project_candidates(name, kind, selected, output, scale):
    """Project recorded detector candidates, grouping all assignments from the same hard event."""
    def read_weights(file):
        yields = defaultdict(float)
        with file.open() as f:
            for row in csv.DictReader(f):
                m = float(row["mass_gev"])
                if 110 <= m < 160:
                    key = (int(row["source"]), int(row["channel"]), round(m, 6))
                    yields[key] += float(row["generator_weight"]) * float(
                        row["response_probability"]
                    )
        return yields

    nominal = read_weights(selected)
    observed = read_weights(output)
    if set(nominal) != set(observed) or any(
        not np.isclose(nominal[k], v, rtol=2e-7, atol=1e-13)
        for k, v in observed.items()
    ):
        raise ValueError(f"Raw mass/weight replay disagrees for {name}")
    moments = {key: defaultdict(lambda: defaultdict(float)) for key in OBS}
    with output.open() as f:
        for row in csv.DictReader(f):
            i = int(row["source"])
            flav = int(row["channel"]) - 1
            w = (
                float(row["generator_weight"])
                * float(row["response_probability"])
                * scale
            )
            for var, edges in OBS.items():
                nbin = len(edges) - 1
                j = np.searchsorted(edges, float(row[var]), side="right") - 1
                if not 0 <= j < nbin:
                    raise ValueError(f"{var} outside released edges")
                moments[var][i][flav * nbin + j] += w
    result = dict(
        name=name,
        category=kind,
        candidate_sha256=hashlib.sha256(selected.read_bytes()).hexdigest(),
        normalization_fb=scale,
        events=len({k[0] for k in nominal}),
        observables={},
    )
    for var, events in moments.items():
        rates = defaultdict(float)
        cov = defaultdict(float)
        for cells in events.values():
            for i, w in cells.items():
                rates[i] += w
                for j, v in cells.items():
                    if j >= i:
                        cov[i, j] += w * v
        result["observables"][var] = dict(
            rates_fb=[[int(i), w] for i, w in sorted(rates.items())],
            source_covariance_fb2=[
                [int(i), int(j), w] for (i, j), w in sorted(cov.items())
            ],
        )
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in (
        "manifest",
        "candidates",
        "rare_campaign",
        "rare_spectra",
        "executable",
        "scratch",
        "output",
    ):
        p.add_argument(name, type=Path)
    p.add_argument("--jobs", type=int, default=5)
    p.add_argument(
        "--completed",
        type=Path,
        help="For a pilot, include only named samples from completed replay log",
    )
    p.add_argument(
        "--coverage",
        type=Path,
        help="Scope and sampling factors of the independently verified spectrum",
    )
    a = p.parse_args()
    a.scratch.mkdir(parents=True, exist_ok=True)
    permitted = (
        {
            line.split()[0]
            for line in a.completed.read_text().splitlines()
            if len(line.split()) == 2
        }
        if a.completed
        else None
    )
    coverage = (
        {s["sample"]: s for s in json.loads(a.coverage.read_text())["samples"]}
        if a.coverage
        else {}
    )
    tasks = []
    for s in json.loads(a.manifest.read_text())["samples"]:
        name = s["name"]
        if permitted is not None and name not in permitted:
            continue
        src = Path(s["shower_completion"]["artifacts"]["roots"][0]["path"])
        norm = s["normalization"]
        selected = a.candidates / (name + ".csv")
        scale = 1000 * norm["target_cross_section_pb"] / norm["denominator_sumw"]
        prefix = coverage.get(name, {}).get("prefix", {})
        if prefix:
            # Stop at the first source outside the previously verified exposure.
            subset = a.scratch / (name + "-prefix-candidates.csv")
            with selected.open() as f, subset.open("w") as out:
                out.write(next(f))
                for line in f:
                    if int(line.split(",", 1)[0]) >= prefix["stop_source"]:
                        break
                    out.write(line)
            selected = subset
            scale *= prefix["sampling_factor"]
        tasks.append(
            (name, s["category"], src, selected, s["seeds"]["analysis"], scale)
        )
    rares = json.loads(a.rare_spectra.read_text())
    for s in rares["prompt_samples"]:
        g = s["generation"]
        n = g["name"]
        src = a.rare_campaign / n
        tasks.append(
            (
                n,
                "extra_prompt",
                src / "shower/events/signal.root",
                src / "gem.csv",
                g["seed"] + 114,
                1000 * g["cross_section_pb"] / g["generated"],
            )
        )
    with ThreadPoolExecutor(a.jobs) as pool:
        data = list(
            pool.map(lambda t: run_sample(t, a.executable.resolve(), a.scratch), tasks)
        )
    a.output.write_text(
        json.dumps(
            dict(
                mass_range_gev=[110, 160],
                flavours=["4e", "4mu", "2e2mu"],
                edges_gev={k: v.tolist() for k, v in OBS.items()},
                samples=data,
            ),
            separators=(",", ":"),
            allow_nan=False,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
