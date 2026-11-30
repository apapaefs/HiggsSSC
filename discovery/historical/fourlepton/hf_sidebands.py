"""Measure tight/loose real-lepton control yields by flavour in the archived unbiased samples."""

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path

import numpy as np
import uproot

from heavy_flavour import PROCESSES

CHANNELS = ("4e", "4mu", "2e2mu")
WINDOWS = ((110, 160), (120, 130))


def process(shard):
    name = shard.parent.name
    (path,) = (shard / "provenance").glob("*-manifest_ssc.json")
    src = path.read_bytes()
    if not path.name.startswith(hashlib.sha256(src).hexdigest()):
        raise ValueError("Manifest checksum mismatch")
    manifest = json.loads(src)
    partition = manifest["reducible_control_partition"]
    (s,) = manifest["samples"]
    (root,) = (shard / "raw/analysis/ssc" / name).glob("*.root")
    norm = s["normalization"]
    if (
        partition["events"] != 10000
        or s["decay_bias"]["enabled"]
        or s["selection_profile"] != "ssc"
    ):
        raise ValueError("Expected unbiased GEM baseline")
    cols = [
        "source_index",
        "cut_mask",
        "generator_weight",
        "hypothesis_probability",
        "lepton_pt",
        "lepton_eta",
        "lepton_phi",
        "lepton_flavour",
        "lepton_charge",
        "lepton_isolation",
    ]
    rows = defaultdict(lambda: defaultdict(float))
    with uproot.open(root) as f:
        for a in f["FourLepton"].iterate(
            cols, library="np", how=dict, step_size="16 MB"
        ):
            take = (a["cut_mask"] & 7) == 7
            if not np.any(take):
                continue
            a = {k: v[take] for k, v in a.items()}
            pt, eta, phi, fl, chg, iso = (
                a["lepton_" + k]
                for k in ("pt", "eta", "phi", "flavour", "charge", "isolation")
            )
            px, py, pz, en = (
                pt * np.cos(phi),
                pt * np.sin(phi),
                pt * np.sinh(eta),
                pt * np.cosh(eta),
            )
            mass = np.sqrt(
                np.maximum(
                    0, en.sum(1) ** 2 - px.sum(1) ** 2 - py.sum(1) ** 2 - pz.sum(1) ** 2
                )
            )
            allowed = np.zeros(len(pt), bool)

            def pair(i, j):
                return np.sqrt(
                    np.maximum(
                        0,
                        2
                        * pt[:, i]
                        * pt[:, j]
                        * (
                            np.cosh(eta[:, i] - eta[:, j])
                            - np.cos(phi[:, i] - phi[:, j])
                        ),
                    )
                )

            for i, j, k, l in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)):
                m1, m2 = pair(i, j), pair(k, l)
                allowed |= (
                    (fl[:, i] == fl[:, j])
                    & (chg[:, i] != chg[:, j])
                    & (fl[:, k] == fl[:, l])
                    & (chg[:, k] != chg[:, l])
                    & (np.minimum(m1, m2) >= 10)
                    & (np.maximum(m1, m2) >= 70)
                    & (np.maximum(m1, m2) <= 100)
                )
            nel = (np.abs(fl) == 11).sum(1)
            if np.any(allowed & ~np.isin(nel, [0, 2, 4])):
                raise ValueError("Invalid flavour")
            channel = np.where(nel == 4, 0, np.where(nel == 0, 1, 2))
            w = (
                a["generator_weight"]
                * a["hypothesis_probability"]
                * np.where(nel == 4, 0.98, 0.99)
            )
            fail = (iso >= 5).sum(1)
            for threshold in (10, 15):
                for lo, hi in WINDOWS:
                    mask = (
                        allowed
                        & (mass >= lo)
                        & (mass < hi)
                        & (iso.max(1) < threshold)
                        & (fail <= 2)
                    )
                    for idx in np.flatnonzero(mask):
                        key = (
                            f"{lo}-{hi}",
                            str(threshold),
                            CHANNELS[channel[idx]],
                            ("4P", "3P1F", "2P2F")[fail[idx]],
                        )
                        rows[key][int(a["source_index"][idx])] += w[idx]
    scale = 1000 * norm["target_cross_section_pb"] / 1000000
    return (
        partition["index"],
        name,
        {
            k: (
                len(v),
                sum(v.values()) * scale,
                sum(x * x for x in v.values()) * scale**2,
            )
            for k, v in rows.items()
        },
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("controls", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--jobs", type=int, default=6)
    a = p.parse_args()
    shards = [a.controls / n / f"{i:05d}" for n in PROCESSES for i in range(100)]
    total = defaultdict(lambda: np.zeros(3))
    with ThreadPoolExecutor(a.jobs) as ex:
        for i, name, rows in ex.map(process, shards):
            for key, values in rows.items():
                total[(name, *key, "all")] += values
                total[(name, *key, ("even", "odd")[i % 2])] += values * np.array(
                    [1, 2, 4]
                )
    result = [
        dict(
            sample=k[0],
            window_gev=k[1],
            max_loose_iso_gev=int(k[2]),
            flavour=k[3],
            region=k[4],
            independent_shards=k[5],
            sources=int(n),
            rate_fb=r,
            mc_se_fb=v**0.5,
        )
        for k, (n, r, v) in sorted(total.items())
    ]
    a.output.write_text(
        json.dumps(
            dict(
                generated_per_process=1000000,
                source_shards_per_process=100,
                response="Four leading crack-accepted leptons in each response hypothesis; massless reconstructed momenta with GEM two-pair mass cuts; marginalize ID and apply trigger once",
                sparse_rows=result,
                missing_row="zero selected sources",
            ),
            indent=2,
            allow_nan=False,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
