"""Compute the paired calorimeter / jet-veto transfer for each genuine-photon multiplicity."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/"mass_scan/gem_range/lepton_tag/background_mc/zee_audit/selection"))
from noise import pass_probability


def calculate(source):
    with np.load(source,allow_pickle=False) as f:
        meta=json.loads(str(f["metadata"]))
        results={}
        for process in ("bkg_prompt_aa","bkg_gamma_j"):
            g=[s for s in meta if s["sample"]==process]
            parts=[]
            for s in g:
                x=f[s["parent"]]
                weight=x["weight"]*s["sigma_pb"]*1000/s["signed_attempted"]*s["n"]/sum(i["n"] for i in g)
                prob=x["cluster"]*pass_probability(x["iso1"],.45)
                if process=="bkg_prompt_aa":
                    prob*=pass_probability(x["iso2"],.45)
                parts.append(np.column_stack([x["mass"],weight*x["old"],weight*prob]))
            data=np.vstack(parts)
            estimates=[]
            for lo,hi in ((70,170),(70,100),(100,130),(130,170),(120,130)):
                m,old,new=data[(data[:,0]>=lo)&(data[:,0]<hi)].T
                ratio=new.sum()/old.sum() if old.sum()>0 else None
                estimates.append(dict(range_gev=[lo,hi],candidates=len(m),jet_veto_fb=old.sum(),calorimeter_fb=new.sum(),
                    ratio=ratio,paired_mc_se=np.linalg.norm(new-ratio*old)/old.sum() if ratio is not None else None))
            results[process]=dict(parents=len(g),attempted=sum(s["n"] for s in g),estimates=estimates)
    return results

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("events",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    a.output.write_text(json.dumps(calculate(a.events),indent=2,allow_nan=False)+"\n")
