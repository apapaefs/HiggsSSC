"""Measure the bottom-fusion diphoton acceptance and test the effect of a resolved b jet."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import ctypes
import hashlib
import importlib.metadata
import os
import json
from pathlib import Path
import sys

import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from signal_rates import measurements, STAGES, BR

COLUMNS=("mass","abscos","pt1","pt2","iso1","iso2","cluster")
SWITCHES={"bbH":"HiggsSM:ffbar2H","ggH":"HiggsSM:gg2H","bgHb":"HiggsSM:qg2Hq"}
PTR=np.ctypeslib.ndpointer(dtype=np.float64,flags="C_CONTIGUOUS")


def sample(job, higgs_mass=125.):
    import pythia8mc
    mode,seed,target,libname=job
    response=ctypes.CDLL(str(libname)).bbh_response
    response.argtypes=[PTR,ctypes.c_size_t,ctypes.c_uint,ctypes.c_uint,PTR]
    response.restype=ctypes.c_int
    gen=pythia8mc.Pythia("",False)
    settings=["Print:quiet = on","Next:numberShowEvent = 0","Next:numberShowInfo = 0",
              "Next:numberShowProcess = 0","Next:numberCount = 0","Tune:pp = 14","PDF:pSet = 13",
              "Beams:eCM = 40000",f"25:m0 = {higgs_mass}","25:onMode = off","25:onIfMatch = 22 22",
              f"{SWITCHES[mode]} = on","Random:setSeed = on",f"Random:seed = {seed}"]
    if mode=="bgHb":
        settings.append("PhaseSpace:pTHatMin = 25.")
    for s in settings:
        if not gen.readString(s):
            raise ValueError(s)
    if not gen.init():
        raise RuntimeError("Failed to initialize the Higgs process")
    rows=np.zeros((target,len(COLUMNS)))
    selected=attempted=failed=0
    while selected<target:
        attempted+=1
        if not gen.next():
            failed+=1
            if failed>max(2,attempted/100):
                raise RuntimeError("Repeated shower failures")
            continue
        info=gen.infoPython()
        ids=sorted((abs(info.id1()),abs(info.id2())))
        if mode=="ggH" and ids!=[21,21]:
            raise ValueError(f"Unexpected hard-process flavours {ids}")
        if mode=="bbH" and ids!=[5,5] or mode=="bgHb" and ids!=[5,21]:
            continue
        if info.weight()!=1:
            raise ValueError("Nonunit PYTHIA source weight")
        if mode=="bgHb" and info.pTHat()<25.-1e-6:
            raise ValueError("Resolved-b sample below generation cut")
        index=selected
        selected+=1
        event=gen.event
        ih=next(i for i in range(3,12) if event[i].id()==25)
        ih=event[ih].iBotCopyId()
        daughters=[event[d].iBotCopyId() for d in event[ih].daughterList()]
        if len(daughters)!=2 or any(event[d].id()!=22 for d in daughters):
            raise ValueError("Ambiguous Higgs daughter photons")
        if not all(event[d].isFinal() for d in daughters):
            # A photon converted by the generator no longer has a stable single-photon response.
            continue
        eta=[event[d].eta() for d in daughters]
        if any(abs(x)<=.1 or abs(x)>=2.5 or 1.01<abs(x)<1.16 for x in eta):
            continue
        particles=[]
        for i in range(event.size()):
            p=event[i]
            if p.isFinal():
                # The cell response itself rejects particles outside radius+0.2 in eta.
                if min(abs(p.eta()-eta[0]),abs(p.eta()-eta[1]))>.65:
                    continue
                particles.append((p.px(),p.py(),p.pz(),p.e(),p.id(),p.charge(),i in daughters,i))
        stable=np.array(particles)
        status=response(stable,len(stable),seed+113,index,rows[index])
        if status<0:
            raise ValueError("Invalid reconstructed angular variable")
    return dict(mode=mode,seed=seed,generated=target,attempts=attempted,failed=failed),rows


def summary(meta, data):
    base=json.loads((HERE.parent/"mode-rates.json").read_text())["gg_h"]
    stats={}
    for mode in SWITCHES:
        arr=np.vstack([data[j] for j,x in enumerate(meta) if x["mode"]==mode])
        x=dict(zip(COLUMNS,arr.T))
        x.update(modern_id=np.zeros(len(arr)),modern_mass=np.zeros(len(arr)))
        eff=measurements(x)
        stages={}
        for stage in ("fiducial","isolated","photon_id","angular","trigger","window"):
            vals=eff[:,STAGES.index(stage)]
            stages[stage]=dict(efficiency=float(vals.mean()),mc_se=float(vals.std(ddof=1)/np.sqrt(len(vals))))
        mass_edges=np.arange(70.,171.)
        mass=np.histogram(x["mass"],mass_edges,weights=eff[:,STAGES.index("trigger")])[0]/len(arr)
        stats[mode]=dict(events=len(arr),cutflow=stages,selected_probability_by_mass=mass.tolist())
    gg=stats["ggH"]["cutflow"]["trigger"]
    reference=base["acceptance"]["trigger"]
    for mode in ("bbH","bgHb"):
        item=stats[mode]["cutflow"]["trigger"]
        ratio=item["efficiency"]/gg["efficiency"]
        error=ratio*np.hypot(item["mc_se"]/item["efficiency"],gg["mc_se"]/gg["efficiency"])
        norm=2.77*BR*1000
        stats[mode].update(ratio_to_pythia_ggf=ratio,ratio_mc_se=error,physical_before_cuts_fb=norm,
            direct_rate_fb=norm*item["efficiency"],direct_mc_se_fb=norm*item["mc_se"],
            anchored_rate_fb=norm*reference*ratio,
            anchored_mc_se_fb=norm*np.hypot(reference*error,ratio*base["mc_error_fb"]["trigger"]/(base["production_pb"]*BR*1000)))
    return {"mass_edges_gev":mass_edges.tolist(),"pythia":"8.318","sqrt_s_tev":40,"m_h_gev":125,"ggf_reference_efficiency":reference,
            "branching_fraction":BR,"production_pb":2.77,"replicas":meta,"results":stats,
            "resolved_b":"bg -> bH with pTHat>25 GeV, conditional efficiency test for a hard b recoil"}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--events",type=int,default=2500,help="Accepted hard-process events per independent replica")
    p.add_argument("--replicas",type=int,default=4)
    p.add_argument("--workers",type=int,default=6)
    p.add_argument("--response",type=Path)
    p.add_argument("--packets",type=Path,default=HERE/"events.npz")
    p.add_argument("--replay",action="store_true")
    p.add_argument("--output",type=Path,default=HERE/"acceptance.json")
    a=p.parse_args()
    if a.replay:
        with np.load(a.packets,allow_pickle=False) as f:
            meta=json.loads(str(f["metadata"]))
            data=[f[f"sample_{j}"] for j in range(len(meta))]
    else:
        if not a.response or not a.response.is_file():
            p.error("Provide the compiled GEM response with --response")
        package=importlib.metadata.distribution("pythia8mc")
        if package.version!="8.318.3":
            p.error("Install pythia8mc==8.318.3 for event regeneration")
        xml=package.locate_file("share/Pythia8/xmldoc")
        if (xml/"Index.xml").is_file():
            os.environ.setdefault("PYTHIA8DATA",str(xml))
        jobs=[(mode,763011+i*1000+j,a.events,a.response.resolve()) for i,mode in enumerate(SWITCHES) for j in range(a.replicas)]
        if a.workers==1:
            result=list(map(sample,jobs))
        else:
            with ProcessPoolExecutor(a.workers) as pool:
                result=list(pool.map(sample,jobs))
        meta=[r for r,_ in result]
        data=[x for _,x in result]
        np.savez_compressed(a.packets,metadata=json.dumps(meta),**{f"sample_{j}":x for j,x in enumerate(data)})
    result=summary(meta,data)
    result["packets_sha256"]=hashlib.sha256(a.packets.read_bytes()).hexdigest()
    a.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
