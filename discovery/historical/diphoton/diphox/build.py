"""Build an integrated-cross-section DIPHOX executable with the SSC photon cuts."""
import argparse
import hashlib
from pathlib import Path
import re
import subprocess
import tarfile

HERE = Path(__file__).resolve().parent
SOURCE_SHA256 = "f94b1beb1c515ceb238124dc9081b01f46822b87dfa3f5e031b038a64afd5fe1"


def build(source, work):
    if hashlib.sha256(source.read_bytes()).hexdigest() != SOURCE_SHA256:
        raise ValueError("Use the authors' original diphox_1.2.tar.gz distribution")
    work.mkdir(parents=True,exist_ok=False)
    with tarfile.open(source) as tar:
        tar.extractall(work,filter="data")
    code = work/"diphox_1.2"
    # Apply the same decision to real emissions, their subtraction counterterms,
    # the virtual corrections, the gluon box and both fragmentation contributions.
    replacements = 0
    for name in ("dir/src/twophotdn.f","onef/src/twophoton.f","twof/src/twophottn.f"):
        p = code/"src"/name
        lines = p.read_text(encoding="latin1").splitlines(True)
        if "twof" in name:
            # DIPHOX samples u=pT**(-expos). Both u limits and its analytic
            # Jacobian depend on expos. A gentler mapping populates the 125 GeV window.
            lines=[line.replace("expos = 7.d0","expos = 1.d0") for line in lines]
        for i,line in enumerate(lines):
            m = re.search(r'mgg2 = 2.d0\*sca\((\w+),(\w+)\)',line)
            if m:
                if "mgg = dsqrt(mgg2)" not in lines[i+1]:
                    raise ValueError("Unexpected mass calculation")
                lines[i+1] += f"      if(gemfid({m[1]},{m[2]},mgg).lt.0.5d0) mgg=-1.d0\n"
                replacements += 1
        p.write_text("".join(lines),encoding="latin1")
    if replacements != 28:
        raise ValueError(f"Unexpected number of fiducial cuts {replacements}")
    bases = code/"basesv5.1"
    subprocess.run(["make","-j6","-f","Makefile.linux","FC=gfortran","CC=cc","CFLAGS=-std=gnu89",
                    "FFLAGS=-O2 -fd-lines-as-comments -std=legacy -fallow-argument-mismatch","SHELL=/bin/sh"],cwd=bases,check=True)
    wd = code/"working"
    (wd/"fiducial.f").write_text((HERE/"fiducial.f").read_text())
    # Integrated runs skip event generation. Trap any attempt to call the
    # experiment-independent PAW event/ntuple writer from an integration.
    names=("histo_init","histo_close","doubletosingled","doubletosingleo","doubletosinglet","ranlux","gfill")
    (wd/"offline.f").write_text("".join(f"      subroutine {n}\n      stop 71\n      end\n" for n in names))
    subprocess.run(["make","-j6","twophot_blic1","FC=gfortran","FFLAGS=-O2 -fd-lines-as-comments -std=legacy -fallow-argument-mismatch",
        "MAIN=twophot_histo.o offline.o fiducial.o isolement.o","CERNLIB="],cwd=wd,check=True)

if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    p.add_argument("work",type=Path)
    a=p.parse_args()
    build(a.source,a.work)
