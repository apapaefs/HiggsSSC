"""Check the absolute LHE weights and the scalar propagator against independent native cards."""

import argparse
import gzip
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile

import numpy as np

from ew_matrix import particles
from ew_prepare_windows import proposal_normalization

HERE = Path(__file__).resolve().parent
BW_THRESHOLD = 1e-5


def propagator(parameters):
    text = parameters.read_text()
    block = re.search(
        r"(?ims)^\s*block\s+mass\b(.*?)(?=^\s*(?:block|decay)\s|\Z)", text
    )[1]
    mass = float(re.search(r"(?m)^\s*25\s+(\S+)", block)[1])
    width = float(re.search(r"(?im)^\s*decay\s+25\s+(\S+)", text)[1])
    return mass, width


def propagator_test(inputs, flavour, libraries, work, limit):
    samples = [inputs / f"{flavour}-115-135-0", inputs / f"{flavour}-135-160-0"]
    subset = work / f"{flavour}.lhe.gz"
    count = 0
    with gzip.open(samples[0] / "unweighted_events.lhe.gz", "rt") as src, gzip.open(
        subset, "wt"
    ) as out:
        for line in src:
            out.write(line)
            if line.strip() == "</event>":
                count += 1
                if count == limit:
                    out.write("</LesHouchesEvents>\n")
                    break
    if count != limit:
        raise ValueError("Too few independent hard sources")
    sq_mass = []
    for ids, _, p, _, _ in particles(subset):
        q = p[np.isin(abs(ids), [11, 13])].sum(0)
        sq_mass.append(q[0] ** 2 - q[1:] @ q[1:])
    sq_mass = np.asarray(sq_mass)
    computed = []
    denominators = []
    for i, sample in enumerate(samples):
        card = sample / "param_card.dat"
        mass, width = propagator(card)
        denominators.append((sq_mass - mass**2) ** 2 + (mass * width) ** 2)
        values = []
        for j, lib in enumerate(libraries):
            output = work / f"{flavour}-{i}-{j}.npz"
            subprocess.run(
                [
                    sys.executable,
                    str(HERE / "ew_matrix.py"),
                    str(lib),
                    str(subset),
                    str(card),
                    str(output),
                ],
                check=True,
                stdout=subprocess.DEVNULL,
            )
            with np.load(output) as packet:
                values.append(packet["matrix_squared"])
        computed.append(values)
    expected = denominators[1] / denominators[0]
    measured = computed[0][0] / computed[1][0]
    difference = float(max(abs(measured / expected - 1)))
    consistency = float(max(abs(computed[0][1] / computed[1][1] - 1)))
    if difference > BW_THRESHOLD or consistency > 1e-10:
        raise ValueError(
            f"Physical scalar or continuum weight differs for {flavour}: {difference}, {consistency}"
        )
    return dict(
        events=count,
        pole_mass_and_width_gev=[propagator(s / "param_card.dat") for s in samples],
        maximum_relative_difference_from_squared_scalar_propagator=difference,
        maximum_relative_change_in_continuum_matrix_element=consistency,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("proposals", "matrix_paths", "output"):
        p.add_argument(name, type=Path)
    p.add_argument("--test-events", type=int, default=24)
    p.add_argument("--packet", type=Path, default=HERE / "importance-candidates.npz")
    a = p.parse_args()
    libraries = json.loads(a.matrix_paths.read_text())
    norms = []
    for src in sorted(a.proposals.glob("*/unweighted_events.lhe.gz")):
        norm = proposal_normalization(src, src.parent.name)
        weights = [w for _, _, _, w, _ in particles(src)]
        if not np.isfinite(weights).all() or np.mean(weights) <= 0:
            raise ValueError("Invalid signed proposal normalization")
        ratio = float(np.mean(weights) / norm["sigma_pb"])
        norms.append(
            dict(
                norm,
                events=len(weights),
                negative_events=int(np.count_nonzero(np.asarray(weights) < 0)),
                negative_source_ids=np.flatnonzero(np.asarray(weights) < 0).tolist(),
                event_mean_pb=float(np.mean(weights)),
                ratio=ratio,
            )
        )
    with tempfile.TemporaryDirectory() as tmp:
        result = {
            f: propagator_test(a.proposals, f, libraries[f], Path(tmp), a.test_events)
            for f in libraries
        }
    with np.load(a.packet) as p:
        hard, mass, meta = p["hard"], p["mass"], json.loads(str(p["metadata"]))
        negative = hard[hard["rate_fb"] < 0]
        if sum(j["negative_events"] for j in norms) != len(negative):
            raise ValueError("Mismatch in signed hard proposal inventory")
        signed = []
        for r in negative:
            selected = mass[
                (mass["case"] == r["case"]) & (mass["source"] == r["source"])
            ]
            signed.append(
                dict(
                    detector_case=meta[r["case"]]["case"],
                    original_source=int(r["source"]),
                    native_reweighted_fb=float(r["rate_fb"]),
                    displayed_candidates=len(selected),
                )
            )
    a.output.write_text(
        json.dumps(
            dict(
                proposal_normalization=norms,
                common_momenta=result,
                sign_convention="The native signed XWGTUP in pb is multiplied by the positive matrix-element ratio, inverse sampling fraction and 1000/N. Repeated detector assignments keep the signed hard weight.",
                negative_target_sources=signed,
            ),
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
