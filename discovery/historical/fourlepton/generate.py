"""Create independent Born-level ggF→H→4l shape samples or stable VBF Higgs samples in an isolated MG5 installation."""

import argparse
from pathlib import Path
import subprocess
import sys


def run(mg5, campaign, masses, events, mode, cores, ecm_gev=40000):
    campaign.mkdir(parents=True, exist_ok=True)
    process = campaign / ("ggH4l" if mode == "ggf" else "vbfH")
    template = [
        "import model sm",
        "add model hgg_plugin",
        "generate g g > h, h > e+ e- mu+ mu- / a",
        "add process g g > h, h > e+ e- e+ e- / a",
        "add process g g > h, h > mu+ mu- mu+ mu- / a",
        f"output {process} -nojpeg",
    ]
    if mode == "vbf":
        template = [
            "import model sm",
            "generate p p > h j j $$ w+ w- z QCD=0",
            f"output {process} -nojpeg",
        ]
    for mass in masses:
        tag = f"m{mass}"
        if (process / "Events" / tag).exists():
            raise FileExistsError(f"Run {tag} already exists in {process}")
        lines = (template if not process.exists() else []) + [
            f"launch {process} -n {tag} --multicore",
            str(cores),
            "done",
            f"set mass 25 {mass}",
            "set decay 25 0.004",
            f"set nevents {events}",
            f"set iseed {811000 + mass}",
            f"set ebeam1 {ecm_gev/2:g}",
            f"set ebeam2 {ecm_gev/2:g}",
            "set pdlabel nn23lo1",
            "set ptl 0",
            "set etal -1",
            "set drll 0",
            "set mmll 0",
            "set cut_decays False",
            "set use_syst False",
        ]
        if mode == "vbf":
            lines.extend(["set ptj 0", "set etaj -1", "set drjj 0", "set mmjj 0"])
        lines.append("done")
        card = campaign / f"{tag}.mg5"
        card.write_text("\n".join(lines) + "\n")
        with (campaign / f"{tag}.log").open("w") as log:
            subprocess.run(
                [sys.executable, str(mg5), str(card)],
                cwd=campaign,
                stdout=log,
                stderr=subprocess.STDOUT,
                check=True,
            )
        output = process / "Events" / tag / "unweighted_events.lhe.gz"
        if not output.is_file():
            raise RuntimeError(f"{output} missing. Inspect {campaign}/{tag}.log")
        print(output, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "mg5", type=Path, help="bin/mg5_aMC in a disposable MG5 3.5.15 installation"
    )
    parser.add_argument("campaign", type=Path)
    parser.add_argument(
        "--masses", type=int, nargs="+", default=[120, 130, 140, 160, 125, 110, 150]
    )
    parser.add_argument("--ecm-gev", type=int, default=40000)
    parser.add_argument("--cores", type=int, default=4)
    parser.add_argument("--mode", choices=["ggf", "vbf"], default="ggf")
    parser.add_argument("--events", type=int, default=10000)
    args = parser.parse_args()
    if args.cores <= 0 or args.events <= 0 or min(args.masses) <= 0:
        parser.error("events and masses must be positive")
    run(
        args.mg5.resolve(),
        args.campaign.resolve(),
        args.masses,
        args.events,
        args.mode,
        args.cores,
        args.ecm_gev,
    )
