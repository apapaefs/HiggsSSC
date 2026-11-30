"""Shower a completed ggF mass-point LHE file using the SSC HwSim template."""

import argparse
import gzip
from pathlib import Path
import re
import subprocess


def shower(lhe, template, destination, seed):
    destination.mkdir(parents=True, exist_ok=False)
    with gzip.open(lhe, "rt") as stream:
        n_events = sum(line.strip().startswith("<event>") for line in stream)
    if n_events <= 0:
        raise ValueError("Empty LHE input")
    (destination / "events").mkdir()
    # nn23lo1 is the MadGraph built-in NNPDF23_lo_as_0130_qed set.
    card = (
        template.read_text()
        .replace("LHEFILE.lhe.gz", str(lhe))
        .replace("FOURLEPTON_RUN", "signal")
    )
    card = card.replace("NNPDF40_lo_as_01180", "NNPDF23_lo_as_0130_qed")
    card = re.sub(r"(NumberOfEvents )\d+", rf"\g<1>{n_events}", card)
    card = re.sub(r"(RandomNumberGenerator:Seed )\d+", rf"\g<1>{seed}", card)
    (destination / "signal.in").write_text(card)
    with (destination / "shower.log").open("w") as log:
        for args in (
            ["Herwig", "read", "signal.in"],
            ["Herwig", "run", "signal.run", "-N", str(n_events)],
        ):
            subprocess.run(
                args, cwd=destination, stdout=log, stderr=subprocess.STDOUT, check=True
            )
    if not (destination / "events/signal.root").is_file():
        raise RuntimeError("Missing shower output")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("lhe", type=Path)
    parser.add_argument("template", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--seed", required=True, type=int)
    args = parser.parse_args()
    shower(args.lhe.resolve(), args.template, args.output, args.seed)
