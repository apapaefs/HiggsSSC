"""Generate separate, disjoint Higgs-mass proposals with the same EW matrix-element library."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shutil
import subprocess
import sys


def make_window(mg, base, target, flav, low, high, events, cores, offset):
    job = target / f"{flav}-{low}-{high}-{offset}"
    proc = job / "process"
    job.mkdir(parents=True, exist_ok=False)

    # The exported source is unchanged. The subprocess grids depend on the proposal
    # pole and must be independently integrated in every interval.
    def ignore(parent, children):
        here = Path(parent)
        skip = {"HTML", "Events", "RunWeb", "rw_me", "rw_me_2", "__pycache__"}
        return {
            name
            for name in children
            if name in skip
            or (here.name.startswith("P") and (name.startswith("G") or name == "Hel"))
        }

    shutil.copytree(base / flav / "process", proc, ignore=ignore, symlinks=True)
    (proc / "Events").mkdir(exist_ok=True)
    (proc / "HTML").mkdir(exist_ok=True)
    # MadGraph stores the input run card of the last public launch in its banner.
    # Every such resonance satisfies |m4l-mpole| < bwcutoff*width in the hard LHE.
    card = job / "window.mg5"
    mass = (low + high) / 2
    width = (high - low) / 20
    seed = 947000 + low * 7 + (flav == "4e") + offset
    card.write_text(
        "\n".join(
            [
                f"launch {proc} -n window --multicore",
                str(cores),
                "done",
                f"set mass 25 {mass}",
                f"set decay 25 {width}",
                "set bwcutoff 10",
                f"set nevents {events}",
                f"set iseed {seed}",
                "set use_syst False",
                "done",
            ]
        )
        + "\n"
    )
    # A previously exported process can carry a reweight card from its pilot.
    # Run this stage on the independent hard sample after creation.
    rw = proc / "Cards/reweight_card.dat"
    if rw.exists():
        rw.rename(proc / "Cards/source_pilot_reweight.txt")
    with (job / "run.log").open("w") as log:
        subprocess.run(
            [sys.executable, str(mg), str(card)],
            cwd=job,
            stdout=log,
            stderr=subprocess.STDOUT,
            check=True,
        )
    if not (proc / "Events/window/unweighted_events.lhe.gz").is_file():
        raise ValueError(f"Missing hard window at {job}")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for n in ("mg5", "broad_campaign", "output"):
        p.add_argument(n, type=Path)
    p.add_argument(
        "--flavours", nargs="+", choices=("mixed", "4e"), default=["mixed", "4e"]
    )
    p.add_argument("--interval", nargs=2, type=int, required=True)
    p.add_argument("--events", type=int, default=6000)
    p.add_argument("--cores", type=int, default=4)
    p.add_argument("--seed-offset", type=int, default=0)
    a = p.parse_args()
    with ThreadPoolExecutor(len(a.flavours)) as ex:
        list(
            ex.map(
                lambda f: make_window(
                    a.mg5.resolve(),
                    a.broad_campaign.resolve(),
                    a.output.resolve(),
                    f,
                    *a.interval,
                    a.events,
                    a.cores,
                    a.seed_offset,
                ),
                a.flavours,
            )
        )
