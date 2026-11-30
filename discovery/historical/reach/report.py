"""Collect the validated fixed-mass and global discovery estimates for the manuscript."""
import argparse
import csv
import json
from pathlib import Path

from inputs import HERE,calendar


def collect(directory):
    measures=[]
    for p in sorted(directory.glob("*.json")):
        x=json.loads(p.read_text())
        if "crossings" not in x:continue
        for r in x["crossings"]:
            measures.append(dict(scenario=x["scenario"],channel=x["channel"],treatment=x.get("treatment","known_rates"),
                power=r["power_requested"],local_fb_inv=r["local_fb_inv"],global_fb_inv=r["global_luminosity_fb_inv"],
                design_months=r["global_design_months"],p_global=r["checked_global_p"],power_checked=r["checked_power"],
                calendar=r["calendar"],calendar_with_design_extension=calendar(r["global_luminosity_fb_inv"],extend=True)))
    return measures


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results",type=Path,default=HERE)
    p.add_argument("--output",type=Path,default=HERE)
    args=p.parse_args();args.output.mkdir(parents=True,exist_ok=True)
    measures=collect(args.results)
    source=[m for m in measures if m["scenario"] in ("simulated","gem","simulated_prefix","simulated_full_qq","simulated_ew_weighted") and
            (m["treatment"]=="photon_on_off_scan" or m["channel"]=="fourlepton")]
    if not source:raise ValueError("No release results")
    head=("Scenario","Channel","Discovery probability","Fixed mass [fb^-1]","Mass scan [fb^-1]",
          "Design months","LHC-like seminar","Slower SSC seminar","Mature-pattern extension used")
    with (args.output/"discovery-summary.csv").open("w",newline="") as f:
        writer=csv.writer(f);writer.writerow(head)
        for s in sorted(source,key=lambda r:(r["scenario"],r["channel"],r["power"])):
            extended=s["calendar_with_design_extension"]
            dates=[extended[k]["seminar"] for k in ("lhc_like","ssc_plan")]
            chosen=",".join(k for k,v in extended.items() if v.get("extrapolated_at_design"))
            writer.writerow([s["scenario"],s["channel"],s["power"],s["local_fb_inv"],s["global_fb_inv"],s["design_months"],*dates,chosen])
    pack=dict(primary=source,all_scenarios=measures,
              scope="Photon normalization fitted with local sidebands; accepted background shape and four-lepton central rates conditioned on the indicated scenario.")
    for name in ("simulated-auxiliary","simulated-control-bound","simulated-combined-shape-envelope","joint-profile","independent-tail","simultaneous-backgrounds","simultaneous","scheduled-looks","instrumental-sweep","tracker-power","ew-profile","ew-null-audit","ew-null-intervals","ew-photon-common-threshold","ew-fourlepton-common-threshold","ew-fourlepton-matched-score","scheduled-looks-ew"):
        path=args.results/(name+".json")
        if path.exists():pack[name]=json.loads(path.read_text())
    for path in args.results.glob("*-coherent-shapes*.json"):
        pack[path.stem]=json.loads(path.read_text())
    (args.output/"discovery-summary.json").write_text(json.dumps(pack,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":main()
