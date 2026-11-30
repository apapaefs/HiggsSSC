"""Write non-Higgs EW shower events with exact target weights and target leading-colour flows."""

import argparse
import gzip
import hashlib
from pathlib import Path

import numpy as np


def prepare(proposal, original, target, output, weights, seed, dimuon, parity, limit):
    with np.load(original) as f, np.load(target) as g:
        checksum = hashlib.sha256(proposal.read_bytes()).hexdigest()
        if checksum != str(f["source_sha256"]) or checksum != str(g["source_sha256"]):
            raise ValueError("Input event mismatch")
        ratios = g["matrix_squared"] / f["matrix_squared"]
        probability = g["flow_probability"]
        flow = g["flow_legs"]
    if np.any(ratios <= 0) or not np.isfinite(ratios).all():
        raise ValueError("Invalid target weights")
    rng = np.random.default_rng(seed)
    rates = []
    markers = []
    hard = []
    origins = []
    used_flow = []
    target_count = len(ratios) if parity is None else (len(ratios) + 1 - parity) // 2
    source_fraction = target_count / len(ratios)
    if limit:
        target_count = min(target_count, limit)
    reader = gzip.open if proposal.suffix == ".gz" else open
    lines = []
    with reader(proposal, "rt") as src:
        idx = -1
        header = None
        for line in src:
            if line.strip() == "<init>":
                header = next(src).split()
                process = next(src).split()
            if line.strip() != "<event>":
                continue
            idx += 1
            record = next(src).split()
            rows = [next(src).split() for _ in range(int(record[0]))]
            rows = [r for r in rows if int(r[1]) in (-1, 1)]
            if parity is not None and idx % 2 != parity:
                continue
            if len(rates) >= target_count:
                continue
            ids = np.array([int(r[0]) for r in rows])
            if len(rows) != 8 or not np.all(
                [int(r[1]) == (-1 if i < 2 else 1) for i, r in enumerate(rows)]
            ):
                raise ValueError("Unexpected LHE status")
            pick = int(rng.random() >= probability[idx, 0])
            used_flow.append(pick)
            legs = flow[idx, pick]
            if set(legs) != set(np.flatnonzero(np.isin(abs(ids), [1, 2, 3, 4]))):
                raise ValueError("Colour flow differs from hard quark legs")
            for i, r in enumerate(rows):
                r[2:6] = ["0", "0", "0", "0"] if i < 2 else ["1", "2", "0", "0"]
                r[-1] = "9."  # unknown helicity after hard spin averaging
                if dimuon and abs(ids[i]) == 11:
                    ids[i] = 13 * np.sign(ids[i])
                    r[0] = str(ids[i])
            for k, leg in enumerate(legs):
                rows[leg][4 + (ids[leg] < 0)] = str(501 + k // 2)
            # A reversible marker in XWGTUP permits a direct audit of exactly which
            # original collisions survive the shower. Physical weights are in the packet.
            marker = 1.0 + len(rates) / 2**17
            rates.append(
                float(record[2]) * ratios[idx] * 1000 / (len(ratios) * source_fraction)
            )
            markers.append(marker)
            origins.append(idx)
            hard.append(
                [[int(r[0])] + [float(r[k]) for k in (9, 6, 7, 8)] for r in rows[2:]]
            )
            values = ["8", "1", f"{marker:.15g}", *record[3:6]]
            lines.append(
                "<event>\n"
                + " ".join(values)
                + "\n"
                + "".join(" ".join(r) + "\n" for r in rows)
                + "</event>\n"
            )
        if idx + 1 != len(ratios) or len(lines) != target_count or header is None:
            raise ValueError("Incomplete source stream")
    # IDWTUP=-4 presents the varied positive source markers to the sequential LHE reader.
    # No auxiliary scalar, decay history, model width or original colour connection is passed to Herwig.
    header[-2] = "-4"
    header[-1] = "1"
    with gzip.open(output, "wt") as f:
        f.write(
            '<LesHouchesEvents version="1.0">\n<header>\n<!-- Full EW non-Higgs hard kinematics. XWGTUP is an audit marker. Use the external physics weights. -->\n</header>\n<init>\n'
        )
        f.write(
            " ".join(header)
            + "\n"
            + f"{np.mean(markers):.15g} 0 {max(markers):.15g} 1\n</init>\n"
        )
        f.writelines(lines)
        f.write("</LesHouchesEvents>\n")
    np.savez_compressed(
        weights,
        rate_fb=rates,
        marker=markers,
        hard_final=hard,
        original_id=origins,
        colour=used_flow,
        source_sha256=checksum,
        shower_input_sha256=hashlib.sha256(output.read_bytes()).hexdigest(),
        proposal_event_count=len(ratios),
        generated_parity_fraction=source_fraction,
        partial_test=bool(limit),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("proposal", "proposal_matrix", "target_matrix", "output", "packet"):
        p.add_argument(name, type=Path)
    p.add_argument("--seed", type=int, required=True)
    p.add_argument("--four-muons", action="store_true")
    p.add_argument("--parity", type=int, choices=(0, 1))
    p.add_argument("--limit", type=int, help="Produce a short detector test packet")
    a = p.parse_args()
    prepare(
        a.proposal,
        a.proposal_matrix,
        a.target_matrix,
        a.output,
        a.packet,
        a.seed,
        a.four_muons,
        a.parity,
        a.limit,
    )
