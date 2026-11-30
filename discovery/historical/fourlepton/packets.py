"""Pack or replay the source-level, weighted historical four-lepton mass candidates."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np


def pack(metadata, directory, output):
    meta = json.loads(metadata.read_text())
    rows = []
    for index, sample in enumerate(meta["samples"]):
        scale = sample["target_fb"] / sample["pre_shower_sumw"]
        prefix = sample.get("prefix", {})
        scale *= prefix.get("sampling_factor", 1.0)
        with (directory / (sample["sample"] + ".csv")).open() as stream:
            for row in csv.DictReader(stream):
                source = int(row["source"])
                if "stop_source" in prefix and source >= prefix["stop_source"]:
                    break
                m = float(row["mass_gev"])
                if 100 <= m < 170:
                    rows.append(
                        (
                            index,
                            source,
                            int(row["channel"]) - 1,
                            m,
                            scale
                            * float(row["response_probability"])
                            * float(row["generator_weight"]),
                        )
                    )
        for key in ("rates_fb", "source_covariance_fb2"):
            del sample[key]
    data = np.array(
        rows,
        dtype=[
            ("sample", "u1"),
            ("source", "u4"),
            ("flavour", "u1"),
            ("mass_gev", "f8"),
            ("rate_fb", "f8"),
        ],
    )
    np.savez_compressed(
        output, metadata=json.dumps(meta, separators=(",", ":")), candidates=data
    )


def replay(inputs, output):
    with np.load(inputs, allow_pickle=False) as f:
        meta = json.loads(str(f["metadata"]))
        rows = f["candidates"]
    for i, s in enumerate(meta["samples"]):
        h = rows[rows["sample"] == i]
        if len(h) == 0:
            s.update(rates_fb=[], source_covariance_fb2=[])
            continue
        ids, src = np.unique(h["source"], return_inverse=True)
        cell = h["flavour"].astype(int) * 140 + ((h["mass_gev"] - 100) * 2).astype(int)
        from scipy.sparse import coo_matrix

        events = coo_matrix((h["rate_fb"], (src, cell)), shape=(len(ids), 420)).tocsr()
        rates = np.asarray(events.sum(axis=0)).flatten()
        cov = (events.T @ events).tocoo()
        s["rates_fb"] = [[int(k), rates[k]] for k in np.where(rates != 0)[0]]
        s["source_covariance_fb2"] = sorted(
            [int(a), int(b), v]
            for a, b, v in zip(cov.row, cov.col, cov.data)
            if a <= b and v != 0
        )
    output.write_text(json.dumps(meta, separators=(",", ":"), allow_nan=False) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    q = p.add_subparsers(dest="action", required=True)
    a = q.add_parser("pack")
    for f in ("metadata", "candidates", "output"):
        a.add_argument(f, type=Path)
    a = q.add_parser("replay")
    for f in ("input", "output"):
        a.add_argument(f, type=Path)
    args = p.parse_args()
    if args.action == "pack":
        pack(args.metadata, args.candidates, args.output)
    else:
        replay(args.input, args.output)
