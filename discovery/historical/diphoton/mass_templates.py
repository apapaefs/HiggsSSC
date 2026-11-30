"""Generate or replay independent mass-dependent modern ggF photon response templates."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import importlib.metadata
import json
import os
from pathlib import Path

import numpy as np

from bbh.acceptance import COLUMNS, sample
from signal_rates import measurements

HERE=Path(__file__).resolve().parent
MASSES=(80,90,100,110,120,125,140,160)
EDGES=np.arange(-10.,10.01,.25)


def replica(job):
    mass,seed,events,lib=job
    receipt, data=sample(("ggH",seed,events,lib),higgs_mass=mass)
    columns=dict(zip(COLUMNS,data.T))
    columns.update(modern_id=np.zeros(events),modern_mass=np.zeros(events))
    w=measurements(columns)[:,4]
    return dict(mass_gev=mass,seed=seed,generated=events,shower_failures=receipt["failed"],
                accepted_weight=float(w.sum()),offset_weights=np.histogram(columns["mass"]-mass,EDGES,weights=w)[0].tolist())


def summarize(records):
    result=[]
    for mass in MASSES:
        rows=[r for r in records if r["mass_gev"]==mass]
        efficiency=np.array([r["accepted_weight"]/r["generated"] for r in rows])
        def central_width(hist):
            c=np.r_[0.,np.cumsum(hist)]
            return np.diff(np.interp([.158655,.841345],c/c[-1],EDGES))[0]/2
        template=np.sum([r["offset_weights"] for r in rows],axis=0)
        widths=np.array([central_width(r["offset_weights"]) for r in rows])
        result.append(dict(mass_gev=mass,efficiency=float(efficiency.mean()),
                    efficiency_mc_se=float(efficiency.std(ddof=1)/len(rows)**.5),
                    core_width_gev=float(central_width(template)),width_mc_se_gev=float(widths.std(ddof=1)/len(rows)**.5),
                    offset_probability_per_decay=(template/sum(r["generated"] for r in rows)).tolist()))
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--response",type=Path)
    p.add_argument("--input",type=Path,default=HERE/"mass-templates.json")
    p.add_argument("--output",type=Path,default=HERE/"mass-templates.json")
    p.add_argument("--workers",type=int,default=6)
    p.add_argument("--events",type=int,default=1500)
    p.add_argument("--replicas",type=int,default=4)
    a=p.parse_args()
    if a.response:
        dist=importlib.metadata.distribution("pythia8mc")
        if dist.version!="8.318.3" or a.replicas<2 or a.events<=0:
            p.error("Use PYTHIA 8.318.3 with positive exposure and two or more replicas")
        xml=dist.locate_file("share/Pythia8/xmldoc")
        if (xml/"Index.xml").is_file():
            os.environ.setdefault("PYTHIA8DATA",str(xml))
        jobs=[(m,812000+100*i+j,a.events,a.response.resolve()) for i,m in enumerate(MASSES) for j in range(a.replicas)]
        with ProcessPoolExecutor(a.workers) as pool:
            records=list(pool.map(replica,jobs))
    else:
        records=json.loads(a.input.read_text())["replicas"]
    a.output.write_text(json.dumps(dict(offset_edges_gev=EDGES.tolist(),replicas=records,templates=summarize(records)),indent=2)+"\n")
