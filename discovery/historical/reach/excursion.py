"""Independently verify the global null with conditional sampling of individual excursions."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import poisson

from scan import HERE, Search
from sideband_scan import SidebandScan


def support(mu):
    if mu==0:return np.array([0])
    return np.arange(max(0,int(poisson.ppf(1e-16,mu))),int(poisson.isf(1e-15,mu))+4)


def law(mu,v,threshold,penalty):
    """Conditional ancillary counts and the critical count for the remaining Poisson law."""
    gi=0 if v[0]>0 else 2
    others=[i for i in range(3) if i!=gi]
    u,k=np.meshgrid(support(mu[others[0]]), support(mu[others[1]]), indexing="ij",sparse=True)
    rest=u*v[others[0]]+k*v[others[1]]
    cut=np.maximum(0,np.floor((threshold+penalty-rest)/v[gi]).astype(int)+1)
    cut+=(cut*v[gi]+rest-penalty<=threshold)
    cut-=((cut>0)&((cut-1)*v[gi]+rest-penalty>threshold))
    rates=poisson.pmf(u,mu[others[0]])*poisson.pmf(k,mu[others[1]])*poisson.sf(cut-1,mu[gi])
    q=rates.ravel()
    useful=q>1e-29
    return dict(index=gi,others=others,values=np.column_stack([np.broadcast_to(x,rates.shape).ravel()[useful] for x in (u,k,cut)]),
                p=q[useful].sum(),cdf=np.cumsum(q[useful])/q[useful].sum() if np.any(useful) else np.array([]))


def truncated(mu,cuts,rng):
    tail=poisson.sf(cuts-1,mu)
    survival=rng.random(len(cuts))*tail
    large=survival>1e-12
    out=cuts.copy()
    out[large]=poisson.isf(survival[large],mu).astype(int)
    # Invert a normalized discrete tail directly for probabilities close to
    # floating-point precision. The chosen events are rare but cannot be dropped.
    for i in np.flatnonzero(~large):
        target=1-survival[i]/tail[i]
        term=np.exp(poisson.logpmf(cuts[i],mu)-np.log(tail[i]))
        total=term
        while total<target and term>1e-16:
            out[i]+=1
            term*=mu/out[i]
            total+=term
    return np.maximum(out,cuts)


def conditioned_cells(means,masks,totals,n,rng):
    cells=rng.poisson(np.broadcast_to(means,(n,len(means))))
    for mask,total in zip(masks,totals):
        if not np.any(mask):
            if np.any(total): raise ValueError("Positive count in empty support")
            continue
        prob=means[mask]
        if prob.sum()==0:
            cells[:,mask]=0
            if np.any(total):raise ValueError("Positive count with zero intensity")
        else:
            cells[:,mask]=rng.multinomial(total,prob/prob.sum())
    return cells


def estimate(model,lumi,threshold,n,seed,quantile=None,gamma_background=None,lepton_background=None):
    sb=hasattr(model,"side_mask")
    mu=lumi*(model.group_rates if sb else np.column_stack([model.b[:,0],np.zeros(len(model.mass)),model.b[:,1]]))
    w=model.weights if sb else np.column_stack([model.llr[:,0],np.zeros(len(model.mass)),model.llr[:,1]])
    # Match the tilt bisection arithmetic of the score being verified for exact
    # ties in pure sparse-lepton scans. The proposal itself uses no exponential tilt.
    lo=np.zeros(len(mu));hi=np.full(len(mu),96. if sb else 32.)
    if sb:
        while True:
            check=hi[:,None]*w
            if np.all((mu*(np.exp(np.clip(check,-100,100))*(check-1)+1)).sum(axis=1)>=16.5):break
            hi*=2.
    for _ in range(48 if sb else 50):
        t=(lo+hi)/2;theta=t[:,None]*w
        exp=np.exp(np.clip(theta,-100,100))
        above=(mu*(exp*(theta-1)+1)).sum(axis=1)>=16.5
        hi=np.where(above,t,hi);lo=np.where(above,lo,t)
    if sb:theta=model.conditional_coefficients(theta)
    penalty=(mu*np.expm1(theta)).sum(axis=1)
    if gamma_background is not None:
        source=next(c for c in model.comp if c["idx"]==0)
        mu[:,0]=lumi*(source["mask"]@gamma_background)
        if sb:mu[:,1]=lumi*(model.side_mask@gamma_background)
    leptons=[c for c in model.comp if c['idx']==1]
    if lepton_background is not None:
        if len(lepton_background)!=len(leptons):raise ValueError('Incorrect number of alternative flavour spectra')
        mu[:,2]=lumi*sum(c['mask']@y for c,y in zip(leptons,lepton_background))
    models=[law(m,tw,threshold,p) for m,tw,p in zip(mu,theta,penalty)]
    pm=np.array([r["p"] for r in models]);rng=np.random.default_rng(seed)
    if pm.sum()==0:
        if quantile is not None:return None
        return dict(probability=0.,mc_se=0.,sum_local_probabilities=0.,max_local_probability=0.,
                    numerical_tail_truncation=True)
    ns=rng.multinomial(n,pm/pm.sum())
    gamma=next((c for c in model.comp if c["idx"]==0),None)
    leps=[c for c in model.comp if c["idx"]==1]
    if leps:
        lepmu=lumi*np.concatenate([c["b"] for c in leps] if lepton_background is None else lepton_background)
        lepmask=np.concatenate([c["mask"] for c in leps],axis=1)
    weights=[]; peaks=[]
    for m,count in enumerate(ns):
        if count==0:continue
        terms=models[m];index=np.searchsorted(terms["cdf"],rng.random(count))
        anc=terms["values"][index];counts=np.zeros((3,count),int)
        counts[terms["others"]]=anc[:,:2].T
        gi=terms["index"];counts[gi]=truncated(mu[m,gi],anc[:,2],rng)
        group=np.zeros((3,count,len(model.mass)),int)
        if gamma:
            masks=[gamma["mask"][m]];totals=[counts[0]]
            if sb:masks.append(model.side_mask[m].astype(bool));totals.append(counts[1])
            means=gamma["b"] if gamma_background is None else gamma_background
            cells=conditioned_cells(lumi*means,masks,totals,count,rng)
            cum=np.pad(cells.cumsum(axis=1),((0,0),(1,0)))
            group[0]=cum[:,gamma["hi"]]-cum[:,gamma["lo"]]
            if sb:group[1]=sum(cum[:,b]-cum[:,a] for a,b in model.intervals)
        if leps:
            cells=conditioned_cells(lepmu,[lepmask[m]],[counts[2]],count,rng)
            off=0
            for c in leps:
                nb=len(c["b"])
                cum=np.pad(cells[:,off:off+nb].cumsum(axis=1),((0,0),(1,0)))
                group[2]+=cum[:,c["hi"]]-cum[:,c["lo"]];off+=nb
        if sb:
            scores=-penalty+group[0]*theta[:,0]+group[1]*theta[:,1]+group[2]*theta[:,2]
        else:
            scores=group[0]*theta[:,0]+group[2]*theta[:,2]-penalty
        if np.any(scores[:,m]<=threshold):
            # A local threshold can exactly tie at an integer count. The sampled
            # law and global score must use precisely the same strict comparison.
            raise ValueError(f"Conditional proposal missed its local threshold at {model.mass[m]} GeV")
        overlaps=(scores>threshold).sum(axis=1)
        weights.extend(pm.sum()/overlaps)
        if quantile is not None:peaks.extend(scores.max(axis=1))
    weights=np.asarray(weights)
    if quantile is not None:
        if weights.mean()<=quantile:return None
        peaks=np.asarray(peaks);order=np.argsort(-peaks,kind="stable")
        i=np.searchsorted(np.cumsum(weights[order])/n,quantile)
        return float(peaks[order[i]])
    return dict(probability=weights.mean(),mc_se=weights.std(ddof=1)/np.sqrt(n),sum_local_probabilities=pm.sum(),
                max_local_probability=pm.max(),mean_multiplicity_reciprocal=weights.mean()/pm.sum())


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("results",type=Path,nargs="+");p.add_argument("--toys",type=int,default=15000)
    p.add_argument("--seed",type=int,default=359012)
    p.add_argument("--output",type=Path,default=HERE/"independent-tail.json")
    a=p.parse_args();rows=[]
    for path in a.results:
        run=json.loads(path.read_text())
        model=(SidebandScan if run.get("treatment")=="photon_on_off_scan" else Search)(run["channel"],run["scenario"])
        for j,r in enumerate(run["crossings"]):
            t=estimate(model,r["global_luminosity_fb_inv"],r["score_threshold"],a.toys,a.seed+j)
            pull=(t["probability"]-r["checked_global_p"])/np.hypot(t["mc_se"],r["checked_global_p_mc_se"])
            if abs(pull)>6:raise ValueError(f"Global independent tail mismatch for {path}, pull {pull}")
            rows.append(dict(file=path.name,requested_power=r["power_requested"],global_p_tilt=r["checked_global_p"],
                        difference_in_standard_errors=pull,**t))
    a.output.write_text(json.dumps(dict(toys_per_check=a.toys,seed=a.seed,results=rows),indent=2)+"\n")


if __name__=="__main__":main()
