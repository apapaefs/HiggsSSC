"""Test flavour transfers to the ATLAS Run 1 four-lepton discovery window."""
import argparse
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
FLAVOURS = ("4mu", "mixed", "4e")
CMS_NAMES = {"4mu": "4mu", "mixed": "2mu2e", "4e": "4e"}
# Run 1 ATLAS Table 2, central values after the full selection over all masses.
# Ordered by energy (7 and 8 TeV). Mixed combines both possible leading pairs.
REDUCIBLE_ALL = {"4mu": [.32, .54], "mixed": [2.82, 5.34], "4e": [3.1, 3.9]}
LUMI = {"4mu": [4.8, 5.8], "mixed": [4.8, 5.8], "4e": [4.8, 5.8]}


def extract(example):
    import hashlib
    import ROOT
    from cms_open_data import SAMPLES

    expected=json.loads((HERE/"cms-opendata.json").read_text())["source_sha256"]
    rows=[]
    for i,year in enumerate(("11","12")):
        for flavour in FLAVOURS:
            name=CMS_NAMES[flavour]
            for source in ("HZZ","ZZ"+name):
                path=example/"rootfiles"/(source+year+".root")
                if hashlib.sha256(path.read_bytes()).hexdigest()!=expected[path.name]:
                    raise ValueError(f"Unexpected CMS input {path.name}")
                f=ROOT.TFile.Open(str(path))
                h=f.Get("demo/mass"+name+"_8TeV")
                b=h.FindBin(125)
                if (h.GetBinLowEdge(b),h.GetBinLowEdge(b+1))!=(120.,130.):
                    raise ValueError("Window edges differ from ATLAS Table 3")
                count=int(h.GetBinContent(b))
                sig,n_gen=SAMPLES[source][i]
                rows.append(dict(energy_tev=i+7,flavour=flavour,process=source,
                                 window_count=count,weight_fb=1000*sig/n_gen))
                f.Close()
    return rows


def calculate(rows):
    atlas=json.loads((HERE/"results.json").read_text())["atlas_run1_fourlepton_120_130"]["by_flavour"]
    mu_fraction=atlas["4mu"][4]/sum(REDUCIBLE_ALL["4mu"])
    result={}
    for flavour in FLAVOURS:
        source=[r for r in rows if r["flavour"]==flavour]
        def yield_and_variance(is_signal):
            pairs=[(r["window_count"], r["weight_fb"]*LUMI[flavour][r["energy_tev"]-7])
                   for r in source if (r["process"]=="HZZ")==is_signal]
            return sum(n*w for n,w in pairs),sum(n*w*w for n,w in pairs)
        signal,vs=yield_and_variance(True)
        zz,vz=yield_and_variance(False)
        ref=atlas[flavour]
        prediction=ref[0]*zz/signal
        result[flavour]=dict(zz_events=prediction,zz_mc_se=prediction*math.sqrt(vs/signal**2+vz/zz**2),
            zz_from_atlas_signal_normalization_se=prediction*ref[1]/ref[0],atlas_zz_events=ref[2],
            zz_ratio=prediction/ref[2],reducible_events=mu_fraction*sum(REDUCIBLE_ALL[flavour]),
            atlas_reducible_events=ref[4],reducible_ratio=mu_fraction*sum(REDUCIBLE_ALL[flavour])/ref[4])
    return dict(cms_120_130_rows=rows,atlas_lumi_fb_inv=LUMI,atlas_table2_all_mass_reducible=REDUCIBLE_ALL,
                calibrated_4mu_window_fraction=mu_fraction,window_results=result)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cms-example",type=Path,help="Pinned CMS Open Data example for a fresh extraction")
    p.add_argument("--input",type=Path,default=HERE/"atlas-run1-fourlepton.json")
    p.add_argument("--output",type=Path,default=HERE/"atlas-run1-fourlepton.json")
    a=p.parse_args()
    rows=extract(a.cms_example) if a.cms_example else json.loads(a.input.read_text())["cms_120_130_rows"]
    a.output.write_text(json.dumps(calculate(rows),indent=2,allow_nan=False)+"\n")
