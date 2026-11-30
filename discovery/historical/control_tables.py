"""Export measured four-lepton loose-control rates and the coefficients for instrumental probes."""
import argparse
import csv
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent


def write(hf,controls,output):
    heavy=json.loads(hf.read_text())
    pack=json.loads(controls.read_text())
    flavour=pack["flavours"]
    rows={}
    def template(sample,denominator,selection):
        for window in ("110-160","120-130"):
            for f in flavour:
                for region in ("3P1F","2P2F"):
                    k=(sample,window,f,region)
                    rows[k]=dict(sample=sample,mass_window_gev=window,flavour=f,region=region,
                                 generated_sources=denominator,selected_sources=0,rate_fb=0.,mc_se_fb=0.,
                                 selection=selection)
    for name in ("bkg_zbb_ee","bkg_zbb_mumu","bkg_ttbar"):
        template(name,heavy["generated_per_process"],"leading crack-accepted loose leptons")
    for r in heavy["sparse_rows"]:
        key=(r["sample"],r["window_gev"],r["flavour"],r["region"])
        if key in rows and r["independent_shards"]=="all" and r["max_loose_iso_gev"]==10:
            rows[key].update(selected_sources=r["sources"],rate_fb=r["rate_fb"],mc_se_fb=r["mc_se_fb"])
    coefficients=[]
    for s in pack["control_samples"]:
        name=s["generation"]["name"]
        template(name,s["generation"]["generated"],"best loose four-lepton pairing")
        for r in s["region_coefficients"]:
            f=flavour[r["channel"]-1]
            region=r["region"]
            if region in ("3P1F","2P2F"):
                key=(name,r["window"],f,region)
                if key in rows:
                    rows[key].update(selected_sources=r["source_events"],rate_fb=r["rate_or_coefficient_fb"],
                                     mc_se_fb=r["source_mc_se_fb"])
            else:
                coefficients.append(dict(sample=name,mass_window_gev=r["window"],flavour=f,probe=region,
                    visible_momentum_fraction=r["visible_fraction"],selected_sources=r["source_events"],
                    coefficient_fb=r["rate_or_coefficient_fb"],coefficient_mc_se_fb=r["source_mc_se_fb"]))
    output.mkdir(parents=True,exist_ok=True)
    for file,data in (("loose-control-yields.csv",[rows[k] for k in sorted(rows)]),
                      ("instrumental-probes.csv",sorted(coefficients,key=lambda r:tuple(r.values())[:5]))):
        with (output/file).open("w",newline="") as f:
            writer=csv.DictWriter(f,fieldnames=list(data[0]))
            writer.writeheader()
            writer.writerows(data)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--hf",type=Path,default=HERE/"fourlepton/hf-sidebands.json")
    p.add_argument("--controls",type=Path,default=HERE/"fourlepton_controls/spectra.json")
    p.add_argument("--output",type=Path,default=HERE/"fourlepton_controls")
    a=p.parse_args()
    write(a.hf,a.controls,a.output)
