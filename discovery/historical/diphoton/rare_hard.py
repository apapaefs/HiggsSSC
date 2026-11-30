"""Generate continuum photon samples with disjoint hard final states at 40 TeV."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
GEN = HERE.parents[1] / "mass_scan/gem_range/lepton_tag/background_mc/ew_generate.py"
MODES = ("w_gamma", "z_gamma", "w_gammagamma", "z_gammagamma", "tt_gammagamma")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mg5", type=Path)
    p.add_argument("work", type=Path)
    p.add_argument("--events", type=int, default=10000)
    p.add_argument("--jobs", type=int, default=5)
    p.add_argument("--cores-per-job", type=int, default=2)
    p.add_argument("--seed", type=int, default=6310020)
    p.add_argument("--modes", nargs="+", choices=MODES, default=MODES)
    args = p.parse_args()

    def generate(mode):
        params = dict(pta=10., etaa=4., ptl=0., etal=-1., dral=0., drll=0., draa=0.)
        if mode in ("w_gamma", "z_gamma"):
            # Lepton cut lies below both candidate thresholds. Keep radiative
            # lepton diagrams; a finite electron mass regulates their collinear region.
            params.update(xptl=10.)
        else:
            params.update(mmaa=50., mmaamax=190.)
        command = [sys.executable, str(GEN), "--mg5", str(args.mg5.resolve()),
                   "--process", mode, "--work", str(args.work.resolve()/mode),
                   "--card", str(HERE/"cards"/(mode+".dat")), "--events", str(args.events),
                   "--seed", str(args.seed+MODES.index(mode)), "--cores", str(args.cores_per_job)]
        for key, value in params.items():
            command.extend(["--set", f"{key}={value}"])
        subprocess.run(command, check=True)

    with ThreadPoolExecutor(args.jobs) as pool:
        list(pool.map(generate, args.modes))


if __name__ == "__main__":
    main()
