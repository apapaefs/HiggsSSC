"""Show where finite-simulation closure affects sensitivity across the two-photon scan."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from inputs import HERE,HIST


def make(table,out):
    with table.open() as f:guard=list(csv.DictReader(f))
    with (HIST/"diphoton/sidebands.csv").open() as f:closure=list(csv.DictReader(f))
    masses=np.array([float(r["mass_gev"]) for r in guard])
    fig,axes=plt.subplots(2,1,figsize=(7.3,5.4),sharex=True,layout="constrained")
    for key,color,label in (("nominal","#32688e","Nominal background"),("gem_fake_stress","#a64d37","GEM jet-fake variation")):
        rows=[v for v in closure if v["scenario"]==key and v["samples"]!="pooled"]
        worst=[max(float(v["absolute_plus_se"]) for v in rows if float(v["mass_gev"])==m) for m in masses]
        axes[0].plot(masses,worst,color=color,label=label,lw=1.3)
    axes[0].plot(125,.2,marker="_",color="black",ms=12,mew=2,label="125 GeV closure target")
    axes[0].set(ylabel=r"Largest held-out $|\mu_{\rm spur}|+\sigma_{\rm MC}$",ylim=(0,None))
    p0=np.array([float(r["nominal_fraction"]) for r in guard])
    upper=np.array([float(r["upper_fraction"]) for r in guard])
    p1=np.array([float(r["nominal_test_signal_fraction"]) for r in guard])
    axes[1].plot(masses,(upper-p0)/(p1-p0),color="#83549b",lw=1.3,
                 label="Allowed background change / expected Higgs excess")
    axes[1].axhline(1,color=".4",linestyle="--",lw=1)
    axes[1].set(xlabel="Tested diphoton mass [GeV]",ylabel="Fraction of expected excess",ylim=(0,None),xlim=(80,160))
    for ax in axes:
        ax.axvspan(81.1876,101.1876,color=".7",alpha=.13,zorder=0)
        ax.axvline(125,color=".4",linestyle=":",lw=.9)
        ax.tick_params(direction="in",right=True,top=True)
        ax.legend(frameon=False,fontsize=8)
    fig.savefig(out,metadata={"CreationDate":None,"ModDate":None});plt.close(fig)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--table",type=Path,default=HERE/"simulated-diphoton-coherent-shapes.csv")
    p.add_argument("--output",type=Path,default=HERE/"sideband-closure.pdf")
    a=p.parse_args();make(a.table,a.output)
