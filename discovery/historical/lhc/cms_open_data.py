"""Extract Run 1 data and detector-level MC spectra from CMS Open Data example 5500."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import ROOT

PIN = "c05c526a6b75e6963ea2d75cf2fde49c2cf416ed"
HERE=Path(__file__).resolve().parent
FLAVOURS=("4e","4mu","2mu2e")
# Same physical cross sections [pb], scale factors and denominators as Level2/M4Lnormdatall.cc.
SAMPLES={
    "HZZ":((.0057,299683),(.0065,299973)),
    "ZZ4e":((.067*1.386,1493308),(.077*1.386,1499093)),
    "ZZ4mu":((.067*1.386,1447136),(.077*1.386,1499064)),
    "ZZ2mu2e":((.15*1.386,1479879),(.18*1.386,1497445)),
    "DY50TuneZ":((2475*1.12,36408225),(2955*1.12,29426492)),
    "DY10":((9507*1.12,39909640),(10.742*1.12,6462290)),
    "TTBar":((177.31*.11,9771205),(200.,6423106)),
}


def load(path, flavour, suffix, edges):
    f=ROOT.TFile.Open(str(path),"READ")
    if not f or f.IsZombie(): raise ValueError(f"Cannot read {path}")
    try:
        h=f.Get(f"demo/mass{flavour}_8TeV{suffix}")
        hist_edges=np.array([h.GetBinLowEdge(i+1) for i in range(h.GetNbinsX()+1)])
        idx=np.searchsorted(hist_edges, edges)
        np.testing.assert_allclose(hist_edges[idx],edges)
        return np.array([int(h.Integral(int(a+1),int(b))) for a,b in zip(idx,idx[1:])])
    finally:
        f.Close()


def build(base):
    paths={}
    spectra={}
    windows={"mass_shape":(np.arange(109,161,3),"_low"), "table3":(np.array([110,160]),"")}
    for iy,year in enumerate(("11","12")):
        records={}
        for name in (*SAMPLES.keys(),"DoubleE","DoubleMu"):
            path=base/"rootfiles"/(name+year+".root")
            paths[path.name]=hashlib.sha256(path.read_bytes()).hexdigest()
            records[name]={}
            for flavour in FLAVOURS:
                if name.startswith("ZZ") and name!="ZZ"+flavour: continue
                if name.startswith("Double") and name!=("DoubleE" if flavour=="4e" else "DoubleMu"): continue
                for tag,(edges,suffix) in windows.items():
                    records[name][f"{flavour}/{tag}"]=load(path,flavour,suffix,edges).tolist()
        per_energy={}
        for f in FLAVOURS:
            for tag in windows:
                key=f"{f}/{tag}"
                def norm(sample):
                    X,N=SAMPLES[sample][iy]
                    return np.array(records[sample][key])*1000.*X/N
                rates={g:v.tolist() for g,v in (
                    ("higgs_fb",norm("HZZ")),("zz_fb",norm("ZZ"+f)),
                    ("dy_fb",norm("DY50TuneZ")+norm("DY10")),("ttbar_fb",norm("TTBar")))}
                def variance(sample):
                    cross_section, count = SAMPLES[sample][iy]
                    return norm(sample) * (1000*cross_section/count)
                rates["source_variance_fb2"] = {
                    "higgs": variance("HZZ").tolist(), "zz": variance("ZZ"+f).tolist(),
                    "dy": (variance("DY50TuneZ")+variance("DY10")).tolist(),
                    "ttbar": variance("TTBar").tolist()}
                data=records["DoubleE" if f=="4e" else "DoubleMu"][key]
                per_energy[key]=dict(**rates,data=data)
        spectra[("7","8")[iy]]=per_energy
    return {"source_doi":"10.7483/OPENDATA.CMS.JKB8.RR42","source_revision":PIN,
        "source_sha256":paths,"education_data_lumi_fb_inv":{"7":2.33,"8":11.58},
        "edges_gev":{key:v[0].tolist() for key,v in windows.items()},"rates_and_counts":spectra}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("example",type=Path)
    p.add_argument("--output",type=Path,default=HERE/"cms-opendata.json")
    a=p.parse_args()
    a.output.write_text(json.dumps(build(a.example),indent=2)+"\n")
