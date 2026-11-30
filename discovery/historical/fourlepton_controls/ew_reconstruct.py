"""Shower true non-Higgs EW hard events, verify all source identities and apply GEM selection."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time

import numpy as np
import uproot


def project_shower(
    work,
    src,
    hard,
    marker,
    weight,
    orig,
    allowed,
    seen,
    seed,
    shower,
    template,
    gem,
    observables,
    label,
):
    marker_max = marker[allowed].max()
    root = work / "events/signal.root"
    if not root.is_file():
        subprocess.run(
            [
                sys.executable,
                str(shower),
                str(src),
                str(template),
                str(work),
                "--seed",
                str(seed),
            ],
            check=True,
        )
    with uproot.open(root) as f:
        native = f["Data"]
        values = native["evweight"].array(library="np")
        # Herwig VarNegWeight divides XWGTUP by the largest input weight.
        inferred = np.rint((values * marker_max - 1) * 2**17).astype(int)
        if (
            np.any(inferred < 0)
            or np.any(inferred >= len(weight))
            or not np.allclose(values * marker_max, marker[inferred], rtol=0, atol=5e-9)
        ):
            raise ValueError("Shower weight marker differs from its hard input")
        if np.any(native["numoutgoing"].array(library="np") != 6):
            raise ValueError("Unexpected shower hard state")
        for first in range(0, len(values), 1000):
            stop = min(first + 1000, len(values))
            partons = native["partons"].array(
                entry_start=first, entry_stop=stop, library="np"
            )[:, :, :6]
            ref = hard[inferred[first:stop]]
            np.testing.assert_array_equal(partons[:, 4, :], ref[:, :, 0])
            np.testing.assert_allclose(
                partons[:, :4, :].transpose(0, 2, 1),
                ref[:, :, 1:],
                rtol=3e-6,
                atol=2e-6,
            )
    if not np.isin(inferred, allowed).all():
        raise ValueError("Detector read from an unexpected source interval")
    accepted = np.zeros(len(inferred), bool)
    for j, idx in enumerate(inferred):
        if idx not in seen:
            seen.add(int(idx))
            accepted[j] = True
    sel = work.parent / (label + "gem.csv")
    native_audit = json.loads(
        subprocess.check_output(
            [str(gem), str(root), str(seed + 1), str(sel)], text=True
        )
    )
    if native_audit["entries"] != len(inferred):
        raise ValueError("Different number of detector inputs")
    obs = work.parent / (label + "observables.csv")
    subprocess.run(
        [str(observables), str(root), str(seed + 1), str(sel), str(obs)], check=True
    )
    rows = []
    with sel.open() as f:
        for r in csv.DictReader(f):
            m = float(r["mass_gev"])
            if 100 <= m < 170:
                entry = int(r["source"])
                if not accepted[entry]:
                    continue
                idx = int(inferred[entry])
                if not np.isclose(
                    float(r["generator_weight"]), values[entry], rtol=1e-11
                ):
                    raise ValueError("Native generator marker disagrees")
                rows.append(
                    (
                        int(orig[idx]),
                        int(r["channel"]) - 1,
                        m,
                        weight[idx] * float(r["response_probability"]),
                    )
                )
    obsrows = []
    with obs.open() as f:
        for r in csv.DictReader(f):
            entry = int(r["source"])
            if not accepted[entry]:
                continue
            idx = int(inferred[entry])
            obsrows.append(
                (
                    int(orig[idx]),
                    int(r["channel"]) - 1,
                    float(r["mass_gev"]),
                    weight[idx] * float(r["response_probability"]),
                    float(r["z2_gev"]),
                    float(r["softest_pt_gev"]),
                )
            )
    return (
        rows,
        obsrows,
        dict(
            read_entries=len(inferred),
            first_visits=int(accepted.sum()),
            root_sha256=hashlib.sha256(root.read_bytes()).hexdigest(),
            marker_error=float(np.max(abs(values * marker_max - marker[inferred]))),
        ),
    )


def make_retry(source, path, missing, markers):
    chosen = set(map(int, missing))
    with gzip.open(source, "rt") as src, gzip.open(path, "wt") as dst:
        inside = False
        idx = -1
        for line in src:
            if line.strip() == "<init>":
                dst.write(line)
                dst.write(next(src))
                next(src)
                dst.write(
                    f"{markers[missing].mean():.15g} 0 {markers[missing].max():.15g} 1\n"
                )
                continue
            if line.strip() == "<event>":
                idx += 1
                inside = True
            if not inside or idx in chosen:
                dst.write(line)
            if line.strip() == "</event>":
                inside = False


def run(input_dir, out, shower, template, gem, observables):
    output = out / input_dir.name
    output.mkdir(parents=True, exist_ok=True)
    stamp = output / "audit.json"
    if stamp.exists():
        return
    src = input_dir / "target.lhe.gz"
    with np.load(input_dir / "weights.npz") as f:
        weight = f["rate_fb"]
        marker = f["marker"]
        hard = f["hard_final"]
        orig = f["original_id"]
        if (
            str(f["shower_input_sha256"])
            != hashlib.sha256(src.read_bytes()).hexdigest()
        ):
            raise ValueError(f"Incomplete shower source {input_dir}")
    era, lo, hi, offset = input_dir.name.split("-")
    seed = (
        957007
        + 345 * int(lo)
        + 73 * int(offset)
        + {"mixed": 0, "4e": 19, "4mu": 47}[era]
    )
    seen = set()
    rows = []
    obsrows = []
    attempts = []
    for attempt in range(4):
        allowed = np.asarray(sorted(set(range(len(weight))) - seen), dtype=int)
        if not len(allowed):
            break
        label = f"retry-{attempt}-" if attempt else ""
        work = output / (label + "shower")
        current = src
        if attempt:
            current = output / (label + "target.lhe.gz")
            if not current.is_file():
                make_retry(src, current, allowed, marker)
        additional, pre, record = project_shower(
            work,
            current,
            hard,
            marker,
            weight,
            orig,
            allowed,
            seen,
            seed + 100003 * attempt,
            shower,
            template,
            gem,
            observables,
            label,
        )
        rows.extend(additional)
        obsrows.extend(pre)
        attempts.append(record)
    missing = sorted(set(range(len(weight))) - seen)
    nominal_dtype = [
        ("source", "u4"),
        ("flavour", "u1"),
        ("mass", "f8"),
        ("rate_fb", "f8"),
    ]
    mass = np.array(rows, dtype=nominal_dtype)
    obsdata = np.array(
        obsrows, dtype=nominal_dtype + [("z2", "f8"), ("softest_pt", "f8")]
    )

    def group(data):
        r = {}
        for a in data:
            key = int(a["source"]), int(a["flavour"]), round(float(a["mass"]), 6)
            r[key] = r.get(key, 0.0) + a["rate_fb"]
        return r

    x = group(mass[(mass["mass"] >= 110) & (mass["mass"] < 160)])
    y = group(obsdata)
    if x.keys() != y.keys() or any(
        not np.isclose(x[k], y[k], rtol=2e-7, atol=1e-14) for k in x
    ):
        raise ValueError("Mismatched mass and pre-mass weights")
    np.savez_compressed(output / "selected.npz", mass=mass, observables=obsdata)
    receipt = dict(
        name=input_dir.name,
        generated=len(weight),
        showered=len(seen),
        omitted_original_ids=orig[missing].tolist() if missing else [],
        omitted_hard_rate_fb=float(weight[missing].sum()) if missing else 0.0,
        attempts=attempts,
        selected_rows=len(mass),
        selected_scan_rows=len(obsdata),
        shower_seed=seed,
        detector_seed=seed + 1,
        hard_input_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),
        hard_packet_sha256=hashlib.sha256(
            (input_dir / "weights.npz").read_bytes()
        ).hexdigest(),
        candidate_sha256=hashlib.sha256(
            (output / "selected.npz").read_bytes()
        ).hexdigest(),
        shower_root_sha256=attempts[0]["root_sha256"],
        max_marker_abs_error=max(a["marker_error"] for a in attempts),
    )
    stamp.write_text(json.dumps(receipt, indent=2) + "\n")
    print(input_dir.name, receipt["showered"], len(mass), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("inputs", "output", "shower_script", "template", "gem", "observables"):
        p.add_argument(k, type=Path)
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--wait-for", type=int, default=0)
    a = p.parse_args()
    a.output.mkdir(parents=True, exist_ok=True)
    seen = set()
    ongoing = {}
    with ThreadPoolExecutor(a.jobs) as pool:
        while True:
            for d in sorted(a.inputs.glob("*")):
                if d.name in seen or not (d / ".ready").exists():
                    continue
                seen.add(d.name)
                t = pool.submit(
                    run,
                    d.resolve(),
                    a.output.resolve(),
                    a.shower_script.resolve(),
                    a.template.resolve(),
                    a.gem.resolve(),
                    a.observables.resolve(),
                )
                ongoing[t] = d.name
            for t, n in list(ongoing.items()):
                if t.done():
                    t.result()
                    del ongoing[t]
            if not ongoing and (not a.wait_for or len(seen) >= a.wait_for):
                break
            time.sleep(6)
