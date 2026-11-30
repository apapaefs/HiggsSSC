"""Generate ATLAS-design diphoton fiducial acceptances with independent PYTHIA events."""
import argparse
import concurrent.futures
import json
from pathlib import Path

import numpy as np

HERE=Path(__file__).resolve().parent
MASS=(120,130,140)
CONFIG={
    "ggF":["HiggsSM:gg2H"],
    "VBF":["HiggsSM:ff2Hff(t:ZZ)","HiggsSM:ff2Hff(t:WW)"],
    "VH":["HiggsSM:ffbar2HZ","HiggsSM:ffbar2HW"],
    "ttH":["HiggsSM:gg2Httbar","HiggsSM:qqbar2Httbar"],
}
REF={120:(.36,.26,1.46,119.46),130:(.38,.28,1.54,129.47),140:(.39,.29,1.66,139.41)}
# Published accepted 120 GeV mixture, Table 8. Individual modes are also released.
ACCEPTED=np.array([21.,2.7,1.3,.35])


def generate(job):
    import pythia8mc
    mass,process,events,seed=job
    gen=pythia8mc.Pythia("",False)
    settings=["Print:quiet = on","Next:numberShowEvent = 0","Next:numberShowInfo = 0",
              "Next:numberShowProcess = 0","Next:numberCount = 0","Beams:eCM = 14000",
              "Tune:pp = 14","PDF:pSet = 13","HadronLevel:all = off","PartonLevel:MPI = off",
              "Random:setSeed = on",f"Random:seed = {seed}",f"25:m0 = {mass}","25:onMode = off",
              "25:onIfMatch = 22 22",*[s+" = on" for s in CONFIG[process]]]
    for setting in settings:
        if not gen.readString(setting):raise ValueError(setting)
    if not gen.init():raise RuntimeError("Initialization failed")
    passed=0
    for _ in range(events):
        if not gen.next():raise RuntimeError("Shower failed")
        higgs=[p for p in gen.event if p.id()==25 and len(p.daughterList())==2 and
               all(gen.event[i].id()==22 for i in p.daughterList())]
        if len(higgs)!=1:raise ValueError("Expected one direct Higgs decay")
        g=[gen.event[i] for i in higgs[0].daughterList()]
        pts=sorted(p.pT() for p in g)
        if pts[0]>25 and pts[1]>40 and all(abs(p.eta())<2.37 and not 1.37<abs(p.eta())<1.52 for p in g):
            passed+=1
    return dict(mass=mass,process=process,events=events,seed=seed,accepted=passed)


def project(rows):
    accept=np.array([[sum(r["accepted"] for r in rows if r["mass"]==m and r["process"]==p)/
                      sum(r["events"] for r in rows if r["mass"]==m and r["process"]==p) for p in CONFIG] for m in MASS])
    mix=ACCEPTED/accept[0]
    mix/=mix.sum()
    fid=accept@mix
    high_level=.936
    conditional_id=REF[120][0]/(high_level*fid[0])
    if not 0<conditional_id<=1:raise ValueError("Detector efficiency is not physical")
    window=REF[120][1]/REF[120][0]
    values=[]
    for m,f,by_mode in zip(MASS,fid,accept):
        efficiency=f*high_level*conditional_id
        values.append(dict(mass=m,generated_fiducial_acceptance=f,acceptance_by_mode=dict(zip(CONFIG,by_mode)),
            selection_efficiency=efficiency,published_selection_efficiency=REF[m][0],
            fixed_fractional_width_gev=REF[120][2]*m/120.,published_width_gev=REF[m][2],
            selection_ratio=efficiency/REF[m][0],mass_window_efficiency=efficiency*window,
            published_mass_window_efficiency=REF[m][1],mass_window_ratio=efficiency*window/REF[m][1]))
    return dict(derived=values,offline_id_conditional=conditional_id,conditional_trigger=high_level,
                window_fraction=window,assumed_production_mix=dict(zip(CONFIG,mix)),
                calibration="120 GeV only, non-kinematic efficiencies and production mixture held fixed in the 130/140 GeV tests")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,default=HERE/"acceptance.json")
    p.add_argument("--events",type=int,default=5000)
    p.add_argument("--replicas",type=int,default=3)
    p.add_argument("--workers",type=int,default=6)
    p.add_argument("--replay",type=Path,help="Recompute from archived independent counts")
    a=p.parse_args()
    if a.replay:
        rows=json.loads(a.replay.read_text())["samples"]
    else:
        jobs=[(m,proc,a.events,762001+i*10000+j*100+k) for i,m in enumerate(MASS)
              for j,proc in enumerate(CONFIG) for k in range(a.replicas)]
        with concurrent.futures.ProcessPoolExecutor(a.workers) as pool: rows=list(pool.map(generate,jobs))
    result=project(rows)
    replica=sorted({r["seed"]%100 for r in rows})
    if len(replica)>1:
        leave=[project([r for r in rows if r["seed"]%100!=seed])["derived"] for seed in replica]
        for i,central in enumerate(result["derived"]):
            for name in ("generated_fiducial_acceptance","selection_efficiency","mass_window_efficiency"):
                estimates=[x[i][name] for x in leave]
                central[name+"_mc_se"]=float(np.std(estimates)*np.sqrt(len(replica)-1))
    a.output.write_text(json.dumps(dict(samples=rows,**result),indent=2,allow_nan=False)+"\n")
