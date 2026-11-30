"""Validate and combine disjoint hard-process projections, preserving control estimates separately."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import beta

from generate import SAMPLES
from project import WINDOWS

PROMPT=("ttz","wwz","wzz","zzz","zzz_invisible","ew4ljj_mixed","ew4ljj_4e","ew4ljj_4mu")
CONTROLS=("zlightcharm_jj","wzj","zgamma")
GEM="https://lss.fnal.gov/archive/other/ssc/ssc-gem-tn-93-373.pdf#page=18"


def aggregate(sample_rows):
    names=[row["generation"]["name"] for row in sample_rows]
    if len(set(names))!=len(names) or any(name not in PROMPT+CONTROLS for name in names):
        raise ValueError("Unexpected or repeated process")
    summary={}
    for low,high in WINDOWS:
        key=f"{low}-{high}"
        total=0.
        upper=0.
        error2=0.
        details={}
        for s in sample_rows:
            g=s["generation"]
            name=g["name"]
            data=s["windows"][key]
            n,k=g["generated"],data["candidate_sources"]
            combinations=[(j,rate) for j,rate in s["rates_fb"] if low<=100+(j%140)/2<high]
            if not np.isclose(sum(rate for _,rate in combinations),data["selected_fb"]):
                raise ValueError(f"Window yield/cell mismatch for {name}")
            # Upper bound on the probability of *any* potential selected candidate,
            # since the response probabilities at source level sum to at most one.
            upper_prob=beta.ppf(1-.05/max(1,sum(x in PROMPT for x in names)),k+1,n-k) if k<n else 1.
            bound_fb=upper_prob*1000*g["cross_section_pb"]
            details[name]=dict(**data,candidate_upper_fb=bound_fb if name in PROMPT else None)
            if name in PROMPT:
                total+=data["selected_fb"]
                error2+=data["source_mc_se_fb"]**2
                upper+=bound_fb
        summary[key]=dict(processes=details,prompt_sum_fb=total,prompt_source_mc_se_fb=error2**.5,
                          prompt_simultaneous95_upper_fb=upper)
    # Response coefficients for electron jet fakes only. A jet efficiency for either charge
    # can multiply the charge-summed opportunity coefficient as a conservative per-charge bound.
    probability_e=1/123750
    examples={}
    for row in sample_rows:
        name=row["generation"]["name"]
        if name not in CONTROLS: continue
        scenarios={}
        for lo,hi in WINDOWS:
            for fraction in (.5,1.):
                coeff={label:0. for label in ("je","je+je")}
                for r in row["region_coefficients"]:
                    if r["window"]==f"{lo}-{hi}" and r["visible_fraction"]==fraction and r["region"] in coeff:
                        coeff[r["region"]]+=r["rate_or_coefficient_fb"]
                scenarios[f"{lo}-{hi}/z={fraction}"]={
                    "single_electron_jet_fb":coeff["je"]*probability_e,
                    "two_electron_jets_independent_fb":coeff["je+je"]*probability_e**2,
                    "two_electron_jets_arbitrary_correlation_fb":coeff["je+je"]*probability_e,
                    "raw_opportunity_fb":coeff}
        examples[name]=scenarios
    return dict(mass_edges_gev=[100+.5*i for i in range(141)], flavours=["4e","4mu","2e2mu"],
        generated_domains_cover="direct e/mu decays and stated hard-object generation cuts",
        prompt_samples=[r for r in sample_rows if r["generation"]["name"] in PROMPT],
        control_samples=[r for r in sample_rows if r["generation"]["name"] in CONTROLS],
        pending_samples=[s for s in PROMPT+CONTROLS if s not in names],summary=summary,
        electron_fake_scenario=dict(probability_40gev_quarkjet=probability_e,source=GEM,examples=examples))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("campaign",type=Path,help="Directory with NAME/projection.json, or JSON array of those objects")
    p.add_argument("--output",type=Path,default=Path(__file__).with_name("spectra.json"))
    p.add_argument("--partial",action="store_true",help="Explicitly record every missing process")
    a=p.parse_args()
    if a.campaign.is_dir():
        rows=[json.loads(path.read_text()) for path in sorted(a.campaign.glob("*/projection.json"))]
    else: rows=json.loads(a.campaign.read_text())
    if not rows: p.error("No usable projections")
    result=aggregate(rows)
    if result["pending_samples"] and not a.partial: p.error("Missing: "+", ".join(result["pending_samples"]))
    a.output.write_text(json.dumps(result,separators=(",",":"),allow_nan=False)+"\n")
