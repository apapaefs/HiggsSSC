"""Reweight completed disjoint truth intervals into independently identified GEM shower inputs."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import json
import math
from pathlib import Path
import subprocess
import sys
import time

import numpy as np

from ew_matrix import particles
from ew_target_lhe import prepare

HERE = Path(__file__).resolve().parent


def proposal_normalization(lhe, name):
    with gzip.open(lhe, "rt") as handle:
        for line in handle:
            if line.strip() == "<init>":
                beams = next(handle).split()
                if int(beams[-1]) != 1 or tuple(map(float, beams[2:4])) != (
                    20000.0,
                    20000.0,
                ):
                    raise ValueError(
                        f"Unexpected proposal beams or subprocess count for {name}"
                    )
                sigma, error, *_ = map(float, next(handle).split())
                if not (
                    math.isfinite(sigma)
                    and sigma > 0
                    and math.isfinite(error)
                    and error >= 0
                ):
                    raise ValueError(f"Invalid hard proposal normalization for {name}")
                return dict(
                    id=name, sigma_pb=sigma, se_pb=error, relative_mc_se=error / sigma
                )
    raise ValueError(f"Missing proposal initialization for {name}")


def prepare_window(window, libs, release):
    name = window.name
    f, lo, hi, offset = name.split("-")
    lo, hi, offset = map(int, (lo, hi, offset))
    lhe = window / "process/Events/window/unweighted_events.lhe.gz"
    normalization = proposal_normalization(lhe, name)
    card = window / "process/Cards/param_card.dat"
    s = window / "proposal.npz"
    t = window / "target-colour.npz"
    for lib, file, extra in [(libs[f][0], s, []), (libs[f][1], t, ["--colour"])]:
        if not file.is_file():
            subprocess.run(
                [
                    sys.executable,
                    str(HERE / "ew_matrix.py"),
                    str(lib),
                    str(lhe),
                    str(card),
                    str(file),
                    *extra,
                ],
                check=True,
            )
        if not file.is_file():
            raise RuntimeError("Native matrix evaluation left no output")
    source = np.load(s)["matrix_squared"]
    target = np.load(t)["matrix_squared"]
    n = len(source)
    ratios = target / source
    momenta = []
    true_rates = []
    for ids, status, p, w, aq in particles(lhe):
        v = p[np.isin(abs(ids), (11, 13))].sum(0)
        momenta.append(float(np.sqrt(max(0.0, v[0] ** 2 - v[1:] @ v[1:]))))
        true_rates.append(w * 1000 / n)
    masses = np.array(momenta)
    true_rates = np.array(true_rates) * ratios
    if len(masses) != n or min(masses) < lo - 1e-6 or max(masses) > hi + 1e-6:
        raise ValueError(
            f"Hard mass falls outside the disjoint interval {name}: {masses.min()}–{masses.max()}"
        )

    def stats(mask):
        w = true_rates[mask]
        if not len(w):
            return dict(
                generated=0,
                rate_fb=0.0,
                mc_se_fb=0.0,
                effective_events=0.0,
                largest_fraction=None,
            )
        return dict(
            generated=len(w),
            rate_fb=w.sum(),
            mc_se_fb=np.linalg.norm(w),
            effective_events=w.sum() ** 2 / (w @ w),
            largest_fraction=max(w) / sum(w),
        )

    projections = {
        "all": stats(np.ones(n, bool)),
        "110-160": stats((masses >= 110) & (masses < 160)),
        "120-130": stats((masses >= 120) & (masses < 130)),
    }
    seed = 956011 + lo + offset
    for channel, mu, parity in (
        [(f, False, None)] if f == "mixed" else [("4e", False, 0), ("4mu", True, 1)]
    ):
        dest = release / f"{channel}-{lo}-{hi}-{offset}"
        dest.mkdir(parents=True, exist_ok=True)
        prepare(
            lhe,
            s,
            t,
            dest / "target.lhe.gz",
            dest / "weights.npz",
            seed,
            mu,
            parity,
            None,
        )
        physical = dict(
            proposal_flavour=f,
            reconstructed_target=channel,
            independent_seed_offset=offset,
            truth_window_gev=[lo, hi],
            matrix_targets="Full non-Higgs electroweak tree, same-flavour interference where applicable",
            valid_bounds_gev=[masses.min(), masses.max()],
            generated_source_events=n,
            same_flavour_parity=parity,
            estimator="full_matrix_element_importance",
            hard_rate_diagnostics=projections,
        )
        (dest / "hard.json").write_text(
            json.dumps(physical, indent=2, allow_nan=False) + "\n"
        )
        (dest / "normalization.json").write_text(
            json.dumps(normalization, indent=2, allow_nan=False) + "\n"
        )
        (dest / ".ready").touch()
    print(name, projections["120-130"], flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("windows", "matrix_paths", "release"):
        p.add_argument(k, type=Path)
    p.add_argument("--watch", action="store_true")
    p.add_argument("--jobs", type=int, default=3)
    p.add_argument("--expected", type=int, default=0)
    a = p.parse_args()
    mapping = {
        k: tuple(Path(x).resolve() for x in v)
        for k, v in json.loads(a.matrix_paths.read_text()).items()
    }
    ran = set()
    pending = {}
    with ThreadPoolExecutor(a.jobs) as pool:
        while True:
            for w in sorted(a.windows.iterdir()):
                if (
                    w.name in ran
                    or not (
                        w / "process/Events/window/unweighted_events.lhe.gz"
                    ).is_file()
                ):
                    continue
                if "quit" not in (w / "run.log").read_text()[-400:]:
                    continue
                ran.add(w.name)
                pending[pool.submit(prepare_window, w, mapping, a.release)] = w.name
            for task, name in list(pending.items()):
                if task.done():
                    task.result()
                    del pending[task]
            if not pending and (not a.watch or len(ran) >= a.expected):
                break
            time.sleep(4)
