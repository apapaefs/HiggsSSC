"""Run fresh electroweak samples from the exported matrix elements using helicity sampling."""

import argparse
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import re
import subprocess
import sys

NAMES = ("ew4ljj_mixed", "ew4ljj_4e", "ew4ljj_4mu")


def run(raw, target, name, index, cores):
    dest = target / name
    dest.mkdir(parents=True, exist_ok=False)
    proc = dest / "process"
    # Each launched generator owns its own run cards, integration grids and LHE files.
    subprocess.run(
        [
            "rsync",
            "-a",
            "--exclude",
            "RunWeb",
            "--exclude",
            "G[0-9]*",
            "--exclude",
            "Events/*",
            "--exclude",
            "HTML/*",
            "--exclude",
            "results.dat",
            str(raw / name / "process") + "/",
            str(proc) + "/",
        ],
        check=True,
    )
    cards = proc / "Cards/run_card.dat"
    seed = 931517 + index
    text = cards.read_text()
    for key, value in (("iseed", seed), ("nhel", 1)):
        pattern = rf"(?m)^\s*\S+\s*=\s*{key}\b.*$"
        replace = f"  {value} = {key}"
        if re.search(pattern, text):
            text = re.sub(pattern, replace, text)
        else:
            text += "\n" + replace + "\n"
    cards.write_text(text)
    config = proc / "Cards/me5_configuration.txt"
    with config.open("a") as f:
        f.write(f"\nrun_mode = 2\nnb_core = {cores}\nautomatic_html_opening = False\n")
    (dest / "integration-options.json").write_text(
        json.dumps(dict(iseed=seed, nb_core=cores, nhel=1)) + "\n"
    )
    with (dest / "generate.log").open("w") as f:
        subprocess.run(
            [
                sys.executable,
                str(proc / "bin/generate_events"),
                "pilot",
                "-f",
                "--multicore",
                f"--nb_core={cores}",
                "--laststep=parton",
            ],
            cwd=proc,
            stdout=f,
            stderr=subprocess.STDOUT,
            check=True,
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("exported", type=Path)
    p.add_argument("target", type=Path)
    p.add_argument("--cores", type=int, default=12)
    p.add_argument("--samples", nargs="+", choices=NAMES, default=NAMES)
    a = p.parse_args()
    with ThreadPoolExecutor(len(a.samples)) as pool:
        list(
            pool.map(
                lambda n: run(
                    a.exported.resolve(), a.target.resolve(), n, NAMES.index(n), a.cores
                ),
                a.samples,
            )
        )
