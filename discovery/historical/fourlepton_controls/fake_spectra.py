"""Keep the joint per-source mass vectors for every loose and instrumental four-lepton control."""

import argparse
from collections import defaultdict
import csv
import hashlib
import json
from pathlib import Path

import numpy as np

PROCESSES = ("zlightcharm_jj", "wzj", "zgamma")
FAKE_E = 1.0 / 123750


def project(campaign, destination):
    rows = []
    metadata = {}
    for j, name in enumerate(PROCESSES):
        job = campaign / name
        g = json.loads((job / "generation.json").read_text())
        path = job / "regions.csv"
        metadata[name] = dict(
            hard=g, regions_sha256=hashlib.sha256(path.read_bytes()).hexdigest()
        )
        with path.open() as f:
            for r in csv.DictReader(f):
                m = float(r["mass_gev"])
                if not 100 <= m < 170:
                    continue
                rows.append(
                    (
                        j,
                        int(r["source"]),
                        int(r["channel"]) - 1,
                        m,
                        r["type"],
                        float(r["visible_fraction"]),
                        float(r["weighted_hypotheses"])
                        * 1000
                        * g["cross_section_pb"]
                        / g["generated"],
                    )
                )
    data = np.array(
        rows,
        dtype=[
            ("sample", "u1"),
            ("source", "u4"),
            ("flavour", "u1"),
            ("mass_gev", "f8"),
            ("region", "U16"),
            ("visible_fraction", "f4"),
            ("coefficient_fb", "f8"),
        ],
    )
    np.savez_compressed(
        destination,
        processes=PROCESSES,
        metadata=json.dumps(metadata, separators=(",", ":")),
        events=data,
    )


def summarize(path, output):
    with np.load(path, allow_pickle=False) as f:
        data = f["events"]
        processes = f["processes"].tolist()
    components = {}
    for j, name in enumerate(processes):
        # Jet→electron can be illustrated with GEM Table 3. No uniform muon nor conversion
        # probability was published. Preserve all raw probe coefficients in the NPZ for fits.
        for frac in (0.5, 1.0):
            for joint in ("independent", "correlated"):
                keep = (data["sample"] == j) & (data["visible_fraction"] == frac)
                x = data[keep]
                groups = defaultdict(lambda: defaultdict(float))
                for r in x:
                    term = str(r["region"])
                    if term not in ("je", "je+je"):
                        continue
                    factor = FAKE_E ** (
                        2 if term == "je+je" and joint == "independent" else 1
                    )
                    cell = 140 * int(r["flavour"]) + int(2 * (r["mass_gev"] - 100))
                    groups[int(r["source"])][cell] += r["coefficient_fb"] * factor
                rates = defaultdict(float)
                cov = defaultdict(float)
                for v in groups.values():
                    for i, w in v.items():
                        rates[i] += w
                        for k, y in v.items():
                            if i <= k:
                                cov[i, k] += w * y
                components[f"{name}/{frac}/{joint}"] = dict(
                    rates_fb=[[i, w] for i, w in sorted(rates.items())],
                    source_covariance_fb2=[
                        [i, k, w] for (i, k), w in sorted(cov.items())
                    ],
                )
    output.write_text(
        json.dumps(
            dict(
                mass_edges_gev=[100 + 0.5 * i for i in range(141)],
                flavours=["4e", "4mu", "2e2mu"],
                jet_to_electron=FAKE_E,
                interpretation="sum over eligible charge assignments conditional on GEM 40 GeV quark→electron probability; joint probabilities test independent and fully correlated jets",
                scenarios=components,
            ),
            separators=(",", ":"),
            allow_nan=False,
        )
        + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    q = p.add_subparsers(dest="action", required=True)
    for label in ("pack", "replay"):
        cmd = q.add_parser(label)
        cmd.add_argument("source", type=Path)
        cmd.add_argument("output", type=Path)
    a = p.parse_args()
    (project if a.action == "pack" else summarize)(a.source, a.output)
