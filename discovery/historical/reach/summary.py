"""Reproduce the historical conditional reach tables, dates and discovery figures."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import poisson

from scan import ALPHA, HERE, Search


def write(path,rows):
    with path.open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=rows[0],lineterminator="\n")
        writer.writeheader();writer.writerows(rows)


def median_null_p(b,s,weights):
    """Inclusive null upper tail at the median discrete alternative test statistic."""
    usable=(weights>0)&(b>0)
    if usable.sum()==1:
        i=np.flatnonzero(usable)[0]
        return float(poisson.sf(poisson.ppf(.5,b[i]+s[i])-1,b[i]))
    if usable.sum()!=2: return 1.
    k=np.arange(int(poisson.isf(1e-14,b[1]+s[1]))+1)
    alt4=poisson.pmf(k,b[1]+s[1]);null4=poisson.pmf(k,b[1])
    low,high=0.,float(weights@(b+s+10*np.sqrt(b+s)+30))
    for _ in range(50):
        t=(low+high)/2
        kg=np.floor((t-k*weights[1])/weights[0]).astype(int)+1
        if alt4@poisson.sf(kg-1,b[0]+s[0])>.5:low=t
        else:high=t
    # Lower adjacent threshold includes observations tied with the median.
    kg=np.floor((low-k*weights[1])/weights[0]).astype(int)+1
    return float(null4@poisson.sf(kg-1,b[0]))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=HERE)
    parser.add_argument("--results",type=Path,default=HERE)
    parser.add_argument("--scenario",default="gem")
    parser.add_argument("--power-toys",type=int,default=5000)
    args=parser.parse_args();args.output.mkdir(parents=True,exist_ok=True)
    rows=[]
    for path in sorted(args.results.glob("*.json")):
        record=json.loads(path.read_text())
        if "crossings" not in record:continue
        for r in record["crossings"]:
            rows.append(dict(scenario=record["scenario"],channel=record["channel"],treatment=record.get("treatment","known_rates"),power=r["power_requested"],
                             local_fb_inv=r["local_fb_inv"],local_months=r["local_design_months"],
                             global_fb_inv=r["global_luminosity_fb_inv"],global_months=r["global_design_months"],
                             null_p=r["checked_global_p"],null_mc_se=r["checked_global_p_mc_se"],
                             achieved_power=r["checked_power"],power_mc_se=r["checked_power_mc_se"],
                             bonferroni_sufficient_fb_inv=r["sufficient_bonferroni_fb_inv"],
                             lhc_like_seminar=(r["calendar"]["lhc_like"] or {}).get("seminar","outside published seasons"),
                             ssc_plan_seminar=(r["calendar"]["ssc_plan"] or {}).get("seminar","outside published seasons")))
    write(args.output/"reach.csv",rows)
    for treatment,prefix in (("known_rates",""),("photon_on_off_scan","sideband-")):
        selected=[r for r in rows if r["scenario"]==args.scenario and r["treatment"]==treatment]
        if not any(r["channel"]=="combined" for r in selected):
            continue
        render(args,rows,selected,treatment,prefix)


def render(args,rows,nominal,treatment,prefix):
    from sideband_scan import SidebandScan
    exposure=next(r["global_fb_inv"] for r in nominal if r["channel"]=="combined" and r["power"]==.5)
    fig,axes=plt.subplots(1,2,figsize=(9.3,3.65),layout="constrained")
    probabilities=[]; powers=[]
    for i,(channel,color,label) in enumerate([("diphoton","#347ca6",r"$\gamma\gamma$"),
                                              ("fourlepton","#ae652e",r"$4\ell$"),
                                              ("combined","#282d33","Combined")]):
        onoff=treatment=="photon_on_off_scan" and channel!="fourlepton"
        cm=(SidebandScan if onoff else Search)(channel,args.scenario)
        p=cm.local_median_curve(exposure) if onoff else [
            median_null_p(exposure*b,exposure*s,w) for b,s,w in zip(cm.b,cm.true,cm.llr)]
        for m,value in zip(cm.mass,p): probabilities.append(dict(channel=channel,mass_gev=m,p_median=value))
        axes[0].semilogy(cm.mass,np.maximum(p,1e-20),label=label,color=color)
        central=[r for r in nominal if r["channel"]==channel]
        if not central and channel=='fourlepton':
            inherited=args.scenario
            central=[r for r in rows if r['scenario']==inherited and r['channel']==channel]
        med=next(r["global_fb_inv"] for r in central if r["power"]==.5)
        high=next(r["global_fb_inv"] for r in central if r["power"]==.9)
        for j,lumi in enumerate(np.linspace(.75*med,1.08*high,7)):
            seed=49671+100*i+j
            cut=cm.cutoff(lumi,args.power_toys,seed)
            scores,_=cm.ensemble(lumi,args.power_toys,seed+10000,True)
            power=(scores>cut).mean()
            powers.append(dict(channel=channel,luminosity_fb_inv=lumi,global_power=power,
                               power_mc_se=np.sqrt(power*(1-power)/args.power_toys)))
        subset=[r for r in powers if r["channel"]==channel]
        axes[1].errorbar([r["luminosity_fb_inv"] for r in subset],[r["global_power"] for r in subset],
                         yerr=[r["power_mc_se"] for r in subset],fmt="o-",color=color,ms=3,label=label)
    axes[0].axhline(ALPHA,ls=":",lw=1,color=".45")
    axes[0].set(xlabel="Tested Higgs mass [GeV]",ylabel="Median local background probability",
                ylim=(min(ALPHA*.1,min(r["p_median"] for r in probabilities)*.7),1.1),
                title=f"True mass 125 GeV, {exposure:.2f} fb⁻¹")
    for y in (.5,.9):axes[1].axhline(y,ls=":",lw=1,color=".45")
    axes[1].set(xlabel="Integrated luminosity [fb⁻¹]",ylabel="Global discovery probability",ylim=(0,1.035))
    axes[1].legend(loc="lower right",fontsize=8)
    for ax in axes:ax.tick_params(direction="in",right=True,top=True)
    fig.savefig(args.output/(prefix+"discovery-probability.pdf"),metadata={"CreationDate":None,"ModDate":None})
    plt.close(fig)
    write(args.output/(prefix+"local-probabilities.csv"),probabilities)
    write(args.output/(prefix+"discovery-power.csv"),powers)


if __name__=="__main__":main()
