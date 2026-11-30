"""Tabulate the cumulative signal acceptance and available finite-simulation uncertainties."""
import argparse
import csv
import json
import math
from pathlib import Path

HERE=Path(__file__).resolve().parent


def write(source,output):
    with output.open("w",newline="") as stream:
        w=csv.writer(stream)
        w.writerow(["detector","channel","production","mass_gev","stage","acceptance",
                    "acceptance_mc_se","rate_fb","rate_mc_se_fb","denominator"])
        photon=json.loads((source/"diphoton/mode-rates.json").read_text())
        stages=("generated","fiducial","isolated","photon_id","angular","trigger","window")
        totals={stage:[0.,0.] for stage in stages}
        for name,sample in photon.items():
            born=1000*sample["production_pb"]*sample["branching_fraction"]
            for stage in stages:
                eff=1. if stage=="generated" else sample["acceptance"][stage]
                rate=born if stage=="generated" else sample["rates_fb"][stage]
                error=0. if stage=="generated" else sample["mc_error_fb"][stage]
                totals[stage][0]+=rate
                totals[stage][1]+=error**2
                w.writerow(["GEM","diphoton",name,125,stage,eff,error/born,rate,error,
                            "inclusive production times physical diphoton branching fraction"])
        for stage,(rate,variance) in totals.items():
            born=totals["generated"][0]
            w.writerow(["GEM","diphoton","combined",125,stage,rate/born,math.sqrt(variance)/born,
                        rate,math.sqrt(variance),"sum of seven inclusive production rates times diphoton branching fraction"])
        for s in json.loads((HERE/"fourlepton/gem-signal.json").read_text()):
            for stage,eff in s["cutflow_efficiencies"].items():
                w.writerow(["GEM","fourlepton","gg_h",s["mass_gev"],stage,eff,"","","",
                            "unweighted direct four-lepton ggF sample with shower and detector response"])
        for s in json.loads((HERE/"fourlepton/sdc.json").read_text()):
            for stage,r in s["efficiencies"].items():
                w.writerow(["SDC","fourlepton","gg_h",s["mass_gev"],stage,r["value"],r["mc_error"],
                            "","","generated direct four-electron/muon ggF hard decays"])
        for s in json.loads((HERE/"fourlepton/sdc-vbf.json").read_text()):
            for stage,key in (("four_fiducial_leptons","fiducial_acceptance"),("dilepton_windows","pair_selection_acceptance")):
                w.writerow(["SDC","fourlepton","vbf_h",s["mass_gev"],stage,s[key],
                            s["pair_selection_mc_se"] if key=="pair_selection_acceptance" else "",
                            "","","inclusive VBF production with direct four-lepton decay"])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,default=HERE)
    p.add_argument("--output",type=Path,default=HERE/"signal-cutflows.csv")
    args=p.parse_args()
    write(args.input,args.output)
