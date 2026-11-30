"""Generate a broad scalar proposal for an independent full-amplitude EW reweighting check."""

import argparse
from pathlib import Path
import subprocess
import sys

FLAVOURS = {"mixed": "e+ e- mu+ mu-", "4e": "e+ e- e+ e-"}


def generate_proposal(mg, campaign, flavour, events, cores):
    work = campaign / flavour
    work.mkdir(parents=True, exist_ok=True)
    proc = work / "process"
    card = work / "generate.mg5"
    leptons = FLAVOURS[flavour]
    commands = [
        "set automatic_html_opening False --no_save",
        "import model sm",
        "define p = u u~ c c~ d d~ s s~",
        "define j = p",
        f"generate p p > h j j QCD=0, h > {leptons}",
        f"output {proc} -nojpeg",
        f"launch {proc} -n broad --multicore",
        str(cores),
        "done",
        "set mass 25 125",
        "set decay 25 20",
        "set ebeam1 20000",
        "set ebeam2 20000",
        "set pdlabel nn23lo1",
        "set cut_decays True",
        "set ptl 5",
        "set etal 3",
        "set drll 0.02",
        "set mmll 4",
        "set ptj 10",
        "set etaj 5",
        "set drjj 0.4",
        "set drjl 0",
        "set use_syst False",
        f"set nevents {events}",
        f"set iseed {942031+(flavour=='4e')}",
        "done",
    ]
    card.write_text("\n".join(commands) + "\n")
    with (work / "source.log").open("w") as output:
        subprocess.run(
            [sys.executable, str(mg), str(card)],
            cwd=work,
            stdout=output,
            stderr=subprocess.STDOUT,
            check=True,
        )
    lhe = proc / "Events/broad/unweighted_events.lhe.gz"
    if not lhe.is_file():
        raise RuntimeError(f"No source LHE; inspect {work}/source.log")


def export_matrices(mg, campaign, flavour, cores):
    from ew_colour import build

    work = campaign / flavour
    work.mkdir(parents=True, exist_ok=True)
    leptons = FLAVOURS[flavour]
    card = work / "native-matrices.mg5"
    original = work / "rw-proposal"
    target = work / "rw-target"
    colour = work / "rw-colour"
    commands = [
        "import model sm",
        "define p = u u~ c c~ d d~ s s~",
        "define j = p",
        f"generate p p > h j j QCD=0, h > {leptons}",
        f"output standalone_rw {original} --prefix=int --prefixf2py=0 -f",
        f"generate p p > {leptons} j j / h QCD=0",
        f"output standalone_rw {target} --prefix=int --prefixf2py=1 -f",
    ]
    if any(x.exists() for x in (original, target, colour)):
        raise FileExistsError("Choose a fresh directory for native matrix exports")
    card.write_text("\n".join(commands) + "\n")
    with (work / "matrix-export.log").open("w") as log:
        subprocess.run(
            [sys.executable, str(mg), str(card)],
            cwd=work,
            stdout=log,
            stderr=subprocess.STDOUT,
            check=True,
        )
    lib = "liball_2me." + ("dylib" if sys.platform == "darwin" else "so")
    for d in (original, target):
        subprocess.run(
            ["make", "-j", str(cores), lib], cwd=d / "SubProcesses", check=True
        )
    build(target, colour, cores)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mg5", type=Path)
    p.add_argument("work", type=Path)
    p.add_argument("--flavour", choices=FLAVOURS, required=True)
    p.add_argument("--events", type=int, default=3500)
    p.add_argument("--cores", type=int, default=5)
    p.add_argument("--stage", choices=("proposal", "matrices", "all"), default="all")
    a = p.parse_args()
    if a.stage in ("proposal", "all"):
        generate_proposal(
            a.mg5.resolve(), a.work.resolve(), a.flavour, a.events, a.cores
        )
    if a.stage in ("matrices", "all"):
        export_matrices(a.mg5.resolve(), a.work.resolve(), a.flavour, a.cores)
