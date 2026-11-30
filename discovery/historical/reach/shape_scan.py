"""Calibrate the same sideband score under coherent alternatives to the full continuum spectrum."""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np
from scipy.stats import norm

from excursion import estimate
from inputs import HIST,HERE,calendar,physical,table
from scan import ALPHA
from sideband_scan import SidebandScan


def closure():
    with (HIST/"diphoton/sidebands.csv").open() as f:
        return [dict(scenario=r["scenario"],dataset=r["samples"],mass=float(r["mass_gev"]),
                     amplitude=float(r["absolute_plus_se"]),spurious=float(r["spurious"]),
                     se=float(r["mc_se"]),degree=int(r["degree"]))
                for r in csv.DictReader(f) if r["samples"]!="pooled"]


def shifted(g,mass):
    response=table(HIST/"gem/mass-response.csv")
    width=lambda m:np.interp(m,response["mass_gev"],response["core_width_gev"])
    e=g["edges"];transformed=125+(e-mass)*width(125)/width(mass)
    return np.diff(np.interp(transformed,e,np.r_[0.,np.cumsum(g["s"])]))


def alternatives(model,rows):
    g=model.comp[0]
    e=g["edges"]
    with np.load(HIST/"diphoton/background-variations.npz") as f:
        edges=f["edges"]
        bases={s:physical(np.diff(np.interp(e,edges,np.r_[0.,np.cumsum(f[s+"_rate"])])),e)[0]
               for s in ("nominal","gem_fake_stress","born_mixture","fixed_cone_prompt","jet_veto","positive_correlation","all_gluon","all_quark","mass_dependent_isolation")}
    out={"nominal":g["b"]};details={}
    for source in bases:
        rs=[r for r in rows if r["scenario"]==source]
        if not rs:rs=[r for r in rows if r["scenario"]=="nominal"]
        peak=max((r for r in rs if 82<=r["mass"]<=102),key=lambda r:r["amplitude"])
        edge=[max((r for r in rs if r["mass"]==m),key=lambda r:r["amplitude"]) for m in (80,160)]
        def shape(name,knots,sign):
            trial=bases[source]+sum(sign*r["amplitude"]*shifted(g,r["mass"]) for r in knots)
            if np.any(trial<0):raise ValueError(f"Negative expected background in {name}")
            out[name]=trial;details[name]=dict(source=source,sign=sign,knots=knots)
        if source=="nominal":
            shape("nominal_Z_peak_up",[peak],1)
            shape("nominal_Z_peak_down",[peak],-1)
            shape("nominal_endpoints_up",edge,1)
            shape("nominal_endpoints_down",edge,-1)
        else:
            shape(source+"_Z_peak_up",[peak],1)
            shape(source+"_Z_peak_down",[peak],-1)
    return out,details


def guard(model,rows,variants,output):
    """Choose one statistic before generating data from any of the tested full spectra."""
    gamma=model.comp[0]
    on=gamma['mask'].astype(float)
    off=model.side_mask
    nominal=gamma['b']
    total=(on+off)@nominal
    p_nominal=(on@nominal)/total
    ref=model.ref[:,0]
    leakage=(off[model.anchor]@gamma['s'])/ref[model.anchor]
    true_fraction=(on@nominal+ref)/(total+ref*(1+leakage))
    upper=np.maximum.reduce([(on@y)/((on+off)@y) for y in variants.values()])
    records=[]
    with np.load(HIST/'diphoton/background-variations.npz') as data:
        small=gamma['edges'];large=data['edges']
        frac=np.maximum(0,np.minimum(small[1:,None],large[None,1:])-np.maximum(small[:-1,None],large[None,:-1]))/np.diff(large)
        A=on@frac;D=(on+off)@frac
        for i,mass in enumerate(model.mass):
            h=shifted(gamma,mass);s_on=on[i]@h;s_off=off[i]@h
            largest=upper[i];limiter="coherent-spectrum"
            for key in ('nominal','born_mixture','gem_fake_stress','positive_correlation','all_gluon','jet_veto','fixed_cone_prompt','all_quark','mass_dependent_isolation'):
                if key+'_rate' not in data:continue
                b=data[key+'_rate'];t=D[i]@b;u=A[i]@b;prob=u/t
                v=(A[i]-prob*D[i])/t
                cov=data[key+'_cov'];response=data[key+'_transfer_cov']
                # Eight source parents enter both estimates. Their unknown
                # cross-covariance is bounded by the sum of marginal errors.
                se=np.sqrt(max(0.,v@cov@v))+np.sqrt(max(0.,v@response@v))
                subset=[r for r in rows if r['mass']==mass and r['scenario']==key]
                if not subset:subset=[r for r in rows if r['mass']==mass and r['scenario']=='nominal']
                delta=max(r['amplitude'] for r in subset)
                shift=(u+delta*s_on)/(t+delta*(s_on+s_off))
                bound=max(prob+se,shift)
                if bound>largest:largest=bound;limiter=key
            upper[i]=largest
            h=max((r for r in rows if r['mass']==mass),key=lambda r:r['amplitude'])
            records.append(dict(mass_gev=mass,nominal_fraction=p_nominal[i],upper_fraction=largest,
                              nominal_test_signal_fraction=true_fraction[i],largest_closure=h['amplitude'],
                              limiting_fraction_model=limiter))
    if output:
        with output.open("w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=records[0]);w.writeheader();w.writerows(records)
    # At a mass where the nominal signal is inside the envelope, the search
    # can still identify a sufficiently strong resonance. Keep its upward
    # photon alternative. A pure 125-GeV signal has the actual, unmodified rate.
    test=np.maximum(true_fraction,upper+.1*(true_fraction-p_nominal))
    model.weights[:,0]=np.log(test/upper)
    model.weights[:,1]=np.log((1-test)/(1-upper))
    model.group_rates[:,0]=total*upper
    model.group_rates[:,1]=total*(1-upper)
    model.guard_condition_on_total=True
    return records


def spectrum_kwargs(candidate):
    return candidate if isinstance(candidate,dict) else {'gamma_background':candidate}


def calibrate(m,L,models,n,seed):
    # The scoring weights and centering stay at their nominal values throughout.
    pivot=14.5
    probes={name:estimate(m,L,pivot,500,seed+i,**spectrum_kwargs(y))["probability"] for i,(name,y) in enumerate(models.items())}
    leader=max(probes,key=probes.get)
    order=[leader]+[name for name in models if name!=leader]
    high=-np.inf;limiter=None
    for i,name in enumerate(order):
        y=models[name];lng=seed+400*i
        floor=pivot if limiter is None else high
        if limiter is not None:
            audit=estimate(m,L,high,700,lng,**spectrum_kwargs(y))
            if audit["probability"]+3*audit["mc_se"]<ALPHA*.993:continue
        for j in range(8):
            rate=estimate(m,L,floor,800,lng+j+1,**spectrum_kwargs(y))["probability"]
            if 1.05*ALPHA<rate<2.4*ALPHA:break
            floor+=np.clip(.78*np.log(max(rate,1e-100)/(1.6*ALPHA)),-4.,5.)
        candidate=estimate(m,L,floor,n,lng+81,quantile=ALPHA*.993,**spectrum_kwargs(y))
        if candidate is None:
            candidate=estimate(m,L,floor-.6,n,lng+91,quantile=ALPHA*.993,**spectrum_kwargs(y))
        if candidate is not None and candidate>high:high,limiter=candidate,name
    if limiter is None:raise ValueError("Could not calibrate coherent alternatives")
    return high,limiter


def solve(m,target,models,initial,n,seed):
    L=initial
    history=[]
    for j in range(9):
        cut,limiter=calibrate(m,L,models,min(n,6000),seed)
        scores,_=m.ensemble(L,15000,seed+11001,True)
        p=(scores>cut).mean()
        history.append(dict(luminosity_fb_inv=L,power=p,limiting_model=limiter))
        if abs(p-target)<.004:break
        slope=norm.pdf(norm.ppf(np.clip(p,.015,.985)))*3/max(L,.1)
        L*=1+np.clip((target-p)/(slope*L),-.18,.25)
    for j in range(4):
        cut,limiter=calibrate(m,L,models,n,seed+21001)
        probe,_=m.ensemble(L,3*n,seed+21198,True)
        p=(probe>cut).mean()
        if abs(p-target)<=.0025 or j==3:break
        slope=norm.pdf(norm.ppf(np.clip(p,.02,.98)))*2.8/L
        L+=np.clip((target-p)/slope,-.06*L,.06*L)
    scores,_=m.ensemble(L,2*n,seed+20002,True)
    p=(scores>cut).mean()
    checks={name:estimate(m,L,cut,n,seed+31000+i,**spectrum_kwargs(y)) for i,(name,y) in enumerate(models.items())}
    return dict(target=target,global_fb_inv=L,design_months=1.2*L,checked_power=p,power_mc_se=np.sqrt(p*(1-p)/(2*n)),
                score_threshold=cut,limiting_model=limiter,null_checks=checks,history=history,calendar=calendar(L))


def universal(m,target,initial,n,seed):
    # For each mass under H0, E(exp(score)|photon total)<=1 for all fractions
    # up to the envelope. Markov's inequality and the union bound give this
    # sufficient common threshold for the complete correlated grid.
    threshold=np.log(len(m.mass)/ALPHA)
    L=initial
    for j in range(15):
        scores,_=m.ensemble(L,n,seed,True)
        p=(scores>threshold).mean()
        if abs(p-target)<.002:break
        slope=norm.pdf(norm.ppf(np.clip(p,.02,.98)))*3/max(L,.1)
        L*=1+np.clip((target-p)/(slope*L),-.16,.35)
    scores,_=m.ensemble(L,3*n,seed+100,True);power=(scores>threshold).mean()
    return dict(target=target,sufficient_global_fb_inv=L,design_months=1.2*L,threshold=threshold,
                checked_power=power,mc_se=np.sqrt(power*(1-power)/len(scores)),calendar=calendar(L))


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--channel",choices=("diphoton","combined"),required=True)
    p.add_argument("--nominal-result",type=Path);p.add_argument("--toys",type=int,default=16000);p.add_argument("--output",type=Path)
    p.add_argument("--scenario",default="simulated")
    p.add_argument("--jobs",type=int,choices=(1,2),default=1)
    p.add_argument("--universal-only",action="store_true")
    a=p.parse_args()
    m=SidebandScan(a.channel,a.scenario)
    rows=closure()
    variants,notes=alternatives(m,rows)
    reference=a.nominal_result or HERE/("simulated-"+a.channel+"-sideband-scan.json")
    original=json.loads(reference.read_text())
    if original["scenario"]!=a.scenario or original["channel"]!=a.channel:raise ValueError("Mismatched search")
    # Evaluate what the unprotected nominal threshold would do on each source.
    preliminary={}
    for j,r in enumerate(original["crossings"] if not a.universal_only else []):
        preliminary[str(r["power_requested"])]={k:estimate(m,r["global_luminosity_fb_inv"],r["score_threshold"],2500,771011+j,gamma_background=b)
                                               for k,b in variants.items()}
    output=a.output or HERE/("simulated-"+a.channel+"-coherent-shapes.json")
    envelope=guard(m,rows,variants,output.with_suffix(".csv"))
    sufficient=[universal(m,r["power_requested"],r["global_luminosity_fb_inv"],a.toys,98171+1000*i)
                for i,r in enumerate(original["crossings"])]
    generic=output.with_name(output.stem+"-uniform.json")
    generic.write_text(json.dumps(dict(scenario=a.scenario,channel=a.channel,scope="Uniform familywise size bound for all per-mass photon sideband fractions within the declared envelope; specified lepton rates; nominal injected signal.",guard_at_125=envelope[m.anchor],
                         robust_crossings=sufficient),indent=2)+"\n")
    if a.universal_only:return
    args=[(m,r["power_requested"],variants,r["global_luminosity_fb_inv"],a.toys,994901+1000*i)
          for i,r in enumerate(original["crossings"])]
    if a.jobs==1:
        crossings=[solve(*case) for case in args]
    else:
        # The median and 90% targets have disjoint seeds and no shared draws.
        with ProcessPoolExecutor(max_workers=a.jobs) as pool:
            pending=[pool.submit(solve,*case) for case in args]
            crossings=[task.result() for task in pending]
    output.write_text(json.dumps(dict(scenario=a.scenario,channel=a.channel,scope="Common sideband statistic with mass-dependent transfer envelope calibrated on the enumerated coherent full-spectrum null models; nominal signal-plus-background power.",toy_count=a.toys,
               nominal_threshold_audit=preliminary,model_definitions=notes,guard_at_125=envelope[m.anchor],uniform_sufficient=sufficient,robust_crossings=crossings),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":main()
