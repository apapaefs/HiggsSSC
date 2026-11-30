"""Compare exclusive prompt components and estimate the acceptance of the detector cuts."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

HERE=Path(__file__).resolve().parent
HIST=HERE.parents[1]
sys.path.insert(0,str(HIST.parent/"mass_scan/gem_range/lepton_tag/background_mc/zee_audit/selection"))
from noise import pass_probability


def fixed(path):
    data=json.loads(path.read_text())
    pieces={k:sum(z["pb"] for z in v.values()) for k,v in data["components"].items()}
    # OLD BASES routines reuse their random sequence across subtraction terms.
    # Sum marginal integration errors for a conservative numerical envelope.
    err=sum(z["integration_error_pb"] for v in data["components"].values() for z in v.values())
    return dict(components_pb=pieces,total_pb=sum(pieces.values()),integration_error_sum_pb=err,
                fragmentation_fraction=(pieces["onef"]+pieces["twof"])/sum(pieces.values()))


def run():
    ssc=fixed(HERE/"cone5.json")
    with np.load(HIST/"diphoton/isolation-events.npz",allow_pickle=False) as f:
        sources=[r for r in json.loads(str(f["metadata"])) if r["sample"]=="bkg_prompt_aa"]
        parts=[]
        for s in sources:
            x=f[s["parent"]]
            x=x[(x["mass"]>=120)&(x["mass"]<130)]
            w=x["weight"]*s["sigma_pb"]/s["signed_attempted"]*s["n"]/sum(k["n"] for k in sources)
            bare=w*(x["iso1"]<5.)*(x["iso2"]<5.)/(.988*(.90*.96)**2)
            selected=w*x["cluster"]*pass_probability(x["iso1"],.45)*pass_probability(x["iso2"],.45)
            parts.append(np.column_stack([bare,selected]))
    bare,selected=np.concatenate(parts).T
    eff=selected.sum()/bare.sum()
    se=np.linalg.norm(selected-eff*bare)/bare.sum()
    with np.load(HIST/"diphoton/continuum.npz",allow_pickle=False) as f:
        prompt=f["bkg_prompt_aa_all_rate"][50:60].sum()
    with np.load(HIST/"diphoton/box.npz",allow_pickle=False) as f:
        box=f["rate"][50:60].sum()
    iso=json.loads((HIST/"diphoton/isolation-transfer.json").read_text())
    shower=(prompt+box)*iso["bkg_prompt_aa"]["estimates"][0]["ratio"]
    ssc.update(approximate_fixed_cone_to_detector=eff,transfer_mc_se=se,
        paired_120_130_rows=len(bare),projected_fb=1000*ssc["total_pb"]*eff,
        full_shower_prompt_fb=shower,projected_to_shower_ratio=ssc["total_pb"]*eff*1000/shower)
    atlas=fixed(HIST/"lhc/atlas14/continuum.json")
    response=json.loads((HIST/"lhc/atlas14/acceptance.json").read_text())
    detector=response["offline_id_conditional"]*response["conditional_trigger"]
    atlas.update(signal_to_prompt_detector_transfer=detector,predicted_fb=1000*atlas["total_pb"]*detector,
                 atlas_expected_fb=562.,ratio=1000*atlas["total_pb"]*detector/562.)
    extended=fixed(HERE/"extended-pt.json")
    extended["ratio_to_nominal"]=extended["total_pb"]/ssc["total_pb"]
    return dict(ssc_120_130=ssc,ssc_extended_pt=extended,atlas14_120=atlas)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,default=HERE/"comparison.json")
    a=p.parse_args()
    a.output.write_text(json.dumps(run(),indent=2,allow_nan=False)+"\n")
