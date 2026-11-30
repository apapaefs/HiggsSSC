"""Compare published prompt diphoton predictions with the ATLAS 13 TeV mass spectrum."""
import argparse
import csv
import gzip
import hashlib
import json
from math import sqrt
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE=Path(__file__).resolve().parent
TABLE_SHA256="228330574efc1f4c741461ade50760633b3ba223acdbab0f77645c5535f54d19"


def uncertainty(errors):
    """Quadrature of individual up/down source envelopes within a single bin."""
    down=up=0.
    for e in errors:
        if "symerror" in e:
            a=abs(float(e["symerror"]))
            b=-a
        else:
            a=float(e["asymerror"]["minus"])
            b=float(e["asymerror"]["plus"])
        down+=min(0.,a,b)**2
        up+=max(0.,a,b)**2
    return sqrt(down),sqrt(up)


def run(out):
    raw=gzip.decompress((HERE/"yy_m.json.gz").read_bytes())
    if hashlib.sha256(raw).hexdigest()!=TABLE_SHA256:
        raise ValueError("ATLAS input checksum mismatch")
    tab=json.loads(raw)
    ids=[x["value"] for x in tab["qualifiers"]["Custom Rivet identifier"]]
    names=["data","sherpa","nnlojet_lo","nnlojet_nlo","nnlojet_nnlo","diphox"]
    if ids!=["yy_m","yy_m_SHERPA","yy_m_LO","yy_m_NLO","yy_m_NNLO","yy_m_DIPHOX"]:
        raise ValueError("Unexpected prediction order in ATLAS table")
    rows=[]
    for record in tab["values"]:
        x=record["x"][0]
        row=dict(low_gev=float(x["low"]),high_gev=float(x["high"]))
        for name,entry in zip(names,record["y"]):
            row[name]=float(entry["value"])
            minus,plus=uncertainty(entry["errors"])
            row[name+"_down"]=minus
            row[name+"_up"]=plus
            if name!="data":
                row[name+"_over_data"]=row[name]/row["data"]
        rows.append(row)
    if not all(left["high_gev"]==right["low_gev"] for left,right in zip(rows,rows[1:])):
        raise ValueError("Unexpected gap in the differential cross section")
    out.mkdir(parents=True,exist_ok=True)
    with (out/"spectrum.csv").open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=rows[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    selected=[r for r in rows if r["low_gev"]>=75. and r["high_gev"]<=180.]
    e=np.array([r["low_gev"] for r in selected]+[selected[-1]["high_gev"]])
    centers=(e[:-1]+e[1:])/2
    def values(key):
        return np.array([r[key] for r in selected])
    fig,(ax,bx)=plt.subplots(2,1,figsize=(6.6,5.3),sharex=True,
                             gridspec_kw={"height_ratios":[2,1]},layout="constrained")
    d=values("data")
    ax.errorbar(centers,d,yerr=[values("data_down"),values("data_up")],fmt="o",ms=3,color="black",label="ATLAS data")
    bx.stairs(1+values("data_up")/d,e,baseline=1-values("data_down")/d,fill=True,color="0.88")
    for key,label,color in (("diphox","DIPHOX NLO + fragmentation","#96502f"),
                            ("nnlojet_nnlo","NNLOJET NNLO","#416e9e"),
                            ("sherpa","SHERPA MEPS@NLO","#46815d")):
        ax.stairs(values(key),e,label=label,color=color)
        bx.stairs(values(key)/d,e,color=color)
    bx.axhline(1,color="0.3",linewidth=.7,linestyle=":")
    ax.set(title=r"ATLAS isolated diphotons, 13 TeV, 139 fb$^{-1}$",
           ylabel=r"$\mathrm{d}\sigma/\mathrm{d}m_{\gamma\gamma}$ [pb/GeV]")
    ax.legend(frameon=False,fontsize=9)
    bx.set(xlabel=r"$m_{\gamma\gamma}$ [GeV]",ylabel="Theory / data",xlim=(e[0],e[-1]))
    fig.savefig(out/"fragmentation.pdf",metadata={"CreationDate":None,"ModDate":None})
    plt.close(fig)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=HERE)
    run(parser.parse_args().output)
