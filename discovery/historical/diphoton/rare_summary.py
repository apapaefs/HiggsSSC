"""Combine full finite samples, keeping all photon assignments of each event together."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import beta

from rare_hard import MODES

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/"mass_scan/gem_range/lepton_tag/background_mc/zee_audit/selection"))
from noise import pass_probability

EDGES = np.arange(70.,171.)


def project(root, mode, angle_edges=None):
    folder=root/mode
    receipt_paths=sorted(folder.glob("*/receipt.json"))
    if not receipt_paths:
        raise ValueError(f"Missing shower packets for {mode}")
    pooled=[]
    covered=0
    identities=[]
    for path in receipt_paths:
        r=json.loads(path.read_text())
        if r["sample"]!=mode or r["source_first_event"]!=covered or r["source_stop_event"]-covered!=r["attempted_events"]:
            raise ValueError(f"Unordered or incomplete intervals at {path}")
        covered=r["source_stop_event"]
        if identities and identities[0]["source_lhe_sha256"]!=r["source_lhe_sha256"]:
            raise ValueError(f"Mixed hard sources in {mode}")
        identities.append({k:r[k] for k in ("seed","attempted_events","saved_events","source_first_event","source_stop_event","source_lhe_sha256","packet_sha256","plugin_sha256","card_sha256","root_sha256","cross_section_pb","cross_section_error_pb")})
        packet=path.with_name("packet.csv")
        if hashlib.sha256(packet.read_bytes()).hexdigest()!=r["packet_sha256"]:
            raise ValueError(f"Changed packet {packet}")
        x=np.atleast_1d(np.genfromtxt(packet,delimiter=",",names=True))
        # Each saved event contributes a vector, including zeros from failed
        # shower attempts. Two electron assignments share the same real photon.
        edges=EDGES if angle_edges is None else angle_edges
        z=np.zeros((r["attempted_events"],len(edges)-1))
        previous={}
        for row in x:
            source=int(row["source"])
            if not 0<=source<r["saved_events"]:
                raise ValueError(f"Bad event index in {packet}")
            m=row["mass"]
            near=abs(m-91.1876)<=10.
            photon=.90*(.86 if near else .96)
            other=.90*(.0015 if near else .020) if mode.endswith("_gamma") else photon
            p=[v*row["cluster_"+tag]*pass_probability(row["iso_"+tag],.45)
               for v,tag in ((photon,"g"),(other,"other"))]
            ptlast,unused=previous.get(source,(np.inf,1.))
            if not row["other_pt"]<=ptlast:
                raise ValueError("Photon candidates out of pT order")
            previous[source]=(row["other_pt"],unused*(1.-p[1]))
            if angle_edges is not None and not 80<=m<160:
                continue
            idx=np.searchsorted(edges,m if angle_edges is None else row["abscos"],side="right")-1
            if row["abscos"]<.7 and 0<=idx<z.shape[1]:
                z[source,idx]+=.988*p[0]*p[1]*unused
        pooled.append(z)
    events=np.vstack(pooled)
    sigma,err=identities[0]["cross_section_pb"],identities[0]["cross_section_error_pb"]
    # Every LHE event must be represented exactly once in the sampling denominator.
    hard=json.loads((folder/"hard.json").read_text())
    if (covered, identities[0]["source_lhe_sha256"])!=(hard["generated_events"],hard["lhe_sha256"]):
        raise ValueError(f"Missing final shower interval for {mode}")
    rates=events.mean(axis=0)*(sigma*1000)
    stat=np.cov(events,rowvar=False,ddof=1)*(sigma*1000)**2/covered
    norm=np.outer(rates,rates)*(err/sigma)**2
    if angle_edges is not None:
        return rates,stat,norm,dict(generated=covered,sigma_pb=sigma,sigma_error_pb=err)
    idx=(EDGES[:-1]>=120)&(EDGES[1:]<=130)
    selected_sources=int(np.count_nonzero(events[:,idx].sum(axis=1)>0))
    # A positive response is bounded by the common trigger, one real photon
    # and at most one W or two Z electrons, or the two real photons.
    pg=.90*.96
    pe=.90*.020
    cap=.988*pg*(1-(1-pe)**(2 if mode=="z_gamma" else 1)) if mode.endswith("_gamma") else .988*pg**2
    if np.max(events[:,idx].sum(axis=1))>cap+1e-10:
        raise ValueError("Candidate response exceeds the probability bound")
    cp=float(beta.ppf(.95,selected_sources+1,covered-selected_sources)) if selected_sources<covered else 1.
    return rates,stat,norm,dict(generated=covered,contributing_sources_120_130=selected_sources,
                conservative_95_upper_120_130_fb=cp*sigma*1000*cap,saved=sum(s["saved_events"] for s in identities),
                sigma_pb=sigma,sigma_error_pb=err,rate_120_130_fb=float(rates[idx].sum()),
                mc_error_120_130_fb=float(np.sqrt(stat[np.ix_(idx,idx)].sum())),
                integration_error_120_130_fb=float(np.sqrt(norm[np.ix_(idx,idx)].sum())),
                hard=hard,shards=identities)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("packets",type=Path)
    p.add_argument("output",type=Path)
    args=p.parse_args()
    args.output.mkdir(exist_ok=True,parents=True)
    by_mode={k:project(args.packets,k) for k in MODES}
    (args.output/"rare-rates.json").write_text(json.dumps({k:v[3] for k,v in by_mode.items()},indent=2)+"\n")
    with (args.output/"rare-spectra.csv").open("w",newline="") as f:
        writer=csv.writer(f)
        writer.writerow(["low_gev","high_gev",*MODES])
        for i,(lo,hi) in enumerate(zip(EDGES[:-1],EDGES[1:])):
            writer.writerow([lo,hi,*[v[0][i] for v in by_mode.values()]])
    np.savez_compressed(args.output/"rare-covariance.npz",edges=EDGES,
                        **{k:np.stack(v[1:3]) for k,v in by_mode.items()})

if __name__=="__main__":
    main()
