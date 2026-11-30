"""Test the low-mass ATLAS design cuts against independent direct four-body decays."""
import argparse
import gzip
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np

MASS=(120,130,140)
CHANNEL=("4e","4mu","2e2mu")
LOWER_Z2={120:15.,130:20.,140:30.}
SIGMA={120:2.81,130:6.25,140:9.72}
FILTER={120:.584,130:.633,140:.662}
PUBLISHED=np.array([[.043,.108,.130],[.124,.311,.381],[.239,.563,.709]])


def counts(path,mass):
    stages=np.zeros((3,4),int)
    with gzip.open(path,"rb") as handle:
        for _,elem in ET.iterparse(handle,events=("end",)):
            if elem.tag=="init":
                beams=elem.text.strip().splitlines()[0].split()
                if list(map(float,beams[2:4]))!=[7000.,7000.]:raise ValueError("Expected 14 TeV")
            if elem.tag!="event":continue
            fields=[v.split() for v in elem.text.strip().splitlines()]
            leptons=[q for q in fields[1:1+int(fields[0][0])] if int(q[1])==1 and abs(int(q[0])) in (11,13)]
            ids=np.array([int(q[0]) for q in leptons])
            if len(ids)!=4:raise ValueError("Expected four prompt leptons")
            c={4:0,0:1,2:2}[sum(np.abs(ids)==11)]
            p=np.array([list(map(float,q[6:10])) for q in leptons])
            pt=np.hypot(p[:,0],p[:,1])
            eta=np.abs(np.arcsinh(p[:,2]/pt))
            if float(fields[0][2])<=0:raise ValueError("Expected positive unweighted direct decays")
            stages[c,0]+=1
            elem.clear()
            if np.any((pt<=5)|(eta>=2.7)):continue
            stages[c,1]+=1
            if np.any((pt<=7)|(eta>=2.5)) or np.sum(pt>20)<2:continue
            stages[c,2]+=1
            pairs=[]
            for a,b in combinations(range(4),2):
                if ids[a]+ids[b]==0:
                    z=p[a]+p[b]
                    m=math.sqrt(max(0.,z[3]**2-z[:3]@z[:3]))
                    pairs.append((abs(m-91.1876),a,b,m))
            _,a,b,m1=min(pairs)
            m2=next(q[3] for q in pairs if q[1] not in (a,b) and q[2] not in (a,b))
            if abs(m1-91.1876)<15 and m2>LOWER_Z2[mass]:stages[c,3]+=1
    return dict(mass=mass,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),counts=stages.tolist())


def project(records):
    cells=np.array([r["counts"] for r in records])
    total=cells[:,:,0].sum(axis=1)
    if list(total)!=[10000]*3:raise ValueError("Incomplete hard-event samples")
    rates=np.array([SIGMA[m] for m in MASS])[:,None]*cells[:,:,3]/total[:,None]
    eff=PUBLISHED[1]/rates[1]
    outcome=[]
    for i,m in enumerate(MASS):
        f=cells[i,:,1].sum()/total[i]
        predicted=rates[i]*eff
        p=cells[i,:,3]/total[i]
        p0=cells[1,:,3]/total[1]
        err=predicted*np.sqrt((1-p)/(total[i]*p)+(1-p0)/(total[1]*p0)) if i!=1 else np.zeros(3)
        outcome.append(dict(mass=m,filter_efficiency=f,filter_mc_se=np.sqrt(f*(1-f)/total[i]),
            published_filter=FILTER[m],filter_ratio=f/FILTER[m],absolute_truth_kinematic_fb=rates[i].tolist(),
            detector_transfer=eff.tolist(),expected_selected_fb=predicted.tolist(),
            selected_mc_se_fb=err.tolist(),published_selected_fb=PUBLISHED[i].tolist(),
            selected_ratio=(predicted/PUBLISHED[i]).tolist()))
    return dict(samples=records,flavours=list(CHANNEL),stages=["generated","generator filter","four-lepton kinematics","dilepton mass cuts"],
        normalized_to="ATLAS Table 1 NLO sigma times 4l branching fraction (ggF+VBF), applied to ggF shapes",
        detector_transfer="Calibrated by flavour at 130 GeV; tested at 120 and 140 GeV",
        result=outcome)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--events",type=Path,help="MadGraph ggH4l/Events containing m120, m130, m140")
    p.add_argument("--replay",type=Path)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    records=(json.loads(a.replay.read_text())["samples"] if a.replay else
             [counts(a.events/f"m{m}"/"unweighted_events.lhe.gz",m) for m in MASS])
    a.output.write_text(json.dumps(project(records),indent=2,allow_nan=False)+"\n")
