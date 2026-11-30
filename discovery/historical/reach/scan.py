"""Conditional global discovery power from overlapping exact Poisson mass windows."""
import argparse
from inputs import audited_prefix
import hashlib
import json
import math
import os
from pathlib import Path
import sys

for name in ("OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[name]="1"
import numpy as np
from scipy.optimize import brentq
from scipy.special import gammaincinv, logsumexp
from scipy.stats import norm, poisson
from inputs import HERE,HIST,MASSES,SCENARIOS,calendar,fourlepton,photon
sys.path.insert(0,str(HIST.parent))
from likelihood import ALPHA,fourlepton_counting_reach


class Search:
    def __init__(self,channel,scenario):
        self.channel=channel
        self.mass=MASSES[MASSES>=110.] if channel=="fourlepton" else MASSES
        self.anchor=int(np.flatnonzero(self.mass==125.)[0])
        self.comp=[]
        relative=[]
        if channel!="fourlepton":
            gamma,scale=photon(scenario,self.mass)
            self.comp.append(gamma); relative.append(scale)
        if channel!="diphoton":
            four,scale=fourlepton(self.mass,scenario)
            self.comp.extend(four); relative.extend(scale)
        m=len(self.mass)
        for c,r in zip(self.comp,relative):
            lo,hi=c["lo"],c["hi"]
            c["bw"]=np.r_[0.,np.cumsum(c["b"])][hi]-np.r_[0.,np.cumsum(c["b"])][lo]
            c["sw"]=np.r_[0.,np.cumsum(c["s"])][hi]-np.r_[0.,np.cumsum(c["s"])][lo]
            c["ref"]=c["sw"][self.anchor]*r*(hi>lo)
            c["mask"]=(np.arange(len(c["b"]))>=lo[:,None])&(np.arange(len(c["b"]))<hi[:,None])
        # Combine exclusive lepton flavours in a single count. Each flavour
        # has its own measured mass resolution and corresponding interval.
        self.b=np.zeros((m,2)); self.ref=np.zeros((m,2)); self.true=np.zeros((m,2))
        for c in self.comp:
            c["idx"]=int(c["name"]!="diphoton"); i=c["idx"]
            self.b[:,i]+=c["bw"]; self.ref[:,i]+=c["ref"]; self.true[:,i]+=c["sw"]
        if np.any((self.ref>0)&(self.b<=0)): raise ValueError("Zero background in a tested mass window")
        self.llr=np.log1p(np.divide(self.ref,self.b,out=np.zeros_like(self.b),where=self.b>0))

    def fingerprint(self):
        # Include every mass bin, scan window and the weight used at each
        # hypothesis. Quantisation suppresses immaterial platform roundoff.
        h=hashlib.sha256()
        quantities=[self.mass,self.ref,self.llr]
        for c in self.comp:
            h.update(c["name"].encode())
            quantities.extend([c[k] for k in ("edges","s","b","lo","hi")])
        for q in quantities:
            h.update(np.round(np.asarray(q,dtype="<f8"),10).tobytes())
        return h.hexdigest()

    def ensemble(self,lumi,n,seed,alternative,tilt=True,local_check=False):
        """Draw from a uniform mixture tilted at one mass and compute exact p_b/q."""
        mu=lumi*self.b
        # Choose local alternatives with equal KL divergence from background.
        # This gives every mass a comparable likelihood ratio at its discovery threshold.
        low=np.zeros(len(self.mass));high=np.full(len(self.mass),32.)
        for _ in range(50):
            scale=.5*(low+high)
            theta=np.minimum(scale[:,None]*self.llr,100.)
            divergence=(mu*(np.exp(theta)*(theta-1)+1)).sum(axis=1)
            low=np.where(divergence<16.5,scale,low)
            high=np.where(divergence>=16.5,scale,high)
        theta=scale[:,None]*self.llr
        increase=np.expm1(theta)
        penalties=(mu*increase).sum(axis=1)
        rng=np.random.default_rng(seed)
        scores=[]; weights=[]; local=[]
        for offset in range(0,n,256):
            ns=min(n-offset,256)
            index=rng.integers(len(self.mass),size=ns)
            # Add integer counts by flavour before weighting, so identical
            # four-lepton counts give exactly tied score values.
            counts=np.zeros((2,ns,len(self.mass)),dtype=np.int64)
            for c in self.comp:
                i=c["idx"]
                if alternative:
                    means=np.broadcast_to(lumi*(c["s"]+c["b"]),(ns,len(c["b"])))
                elif tilt:
                    means=lumi*c["b"]*(1+increase[index,i,None]*c["mask"][index])
                else:
                    means=np.broadcast_to(lumi*c["b"],(ns,len(c["b"])))
                cells=rng.poisson(means)
                sums=np.pad(cells.cumsum(axis=1),((0,0),(1,0)))
                counts[i]+=sums[:,c["hi"]]-sums[:,c["lo"]]
            loglr=counts[0]*theta[:,0]+counts[1]*theta[:,1]-penalties
            scores.extend(loglr.max(axis=1))
            if local_check:local.extend(loglr[:,self.anchor])
            if not alternative and tilt:
                weights.extend(np.exp(np.log(len(self.mass))-logsumexp(loglr,axis=1)))
        if local_check:
            return np.array(scores),np.array(weights),np.array(local),theta[self.anchor],penalties[self.anchor]
        return np.array(scores),np.array(weights)

    def unit_power(self,lumi,alpha):
        """Exact power of the on-grid 125 GeV fixed-mass likelihood ratio."""
        b=lumi*self.b[self.anchor]; s=lumi*self.true[self.anchor]
        w=self.llr[self.anchor]
        if b.min()==0:
            i=np.argmax(b)
            count=int(poisson.isf(alpha,b[i]))+1
            return poisson.sf(count-1,b[i]+s[i])
        n=np.arange(1+int(poisson.isf(1e-15,b[1]+s[1])))
        def integer_cuts(x):
            return np.ceil((x-w[1]*n)/w[0]).astype(int)
        p0,p1=poisson.pmf(n,b[1]),poisson.pmf(n,b[1]+s[1])
        def tail(cuts):return p0 @ poisson.sf(cuts-1,b[0])
        hi=float(w@(b+12*np.sqrt(b)+30));lo=0.
        if tail(integer_cuts(hi))>alpha:raise ValueError("Unbracketed local tail")
        for _ in range(45):
            mid=(lo+hi)/2
            if tail(integer_cuts(mid))>alpha:lo=mid
            else:hi=mid
        return p1 @ poisson.sf(integer_cuts(hi)-1,b[0]+s[0])

    def local_cross(self,target,alpha):
        b=self.b[self.anchor];s=self.true[self.anchor]
        if b.min()==0:
            i=np.argmax(b)
            # Enumerating integer critical counts finds the first crossing,
            # including the jumps of the sparse-lepton test. Extend the
            # existing 10,000-count range for high-rate jet stress tests.
            if b[i]<20:
                return fourlepton_counting_reach(s[i],b[i],target,alpha)[0]
            start=1
            while start<10000000:
                counts=np.arange(start,start+2048)
                exposure=gammaincinv(counts,target)/(s[i]+b[i])
                hits=poisson.sf(counts-1,b[i]*exposure)<=alpha
                if hits.any():return float(exposure[np.flatnonzero(hits)[0]])
                start+=len(counts)
            raise ValueError('Critical count above ten million')
        hi=1.
        while self.unit_power(hi,alpha)<target:hi*=2
        return brentq(lambda l:self.unit_power(l,alpha)-target,.001,hi,xtol=.0001)

    def cutoff(self,lumi,n,seed):
        scores,weight=self.ensemble(lumi,n,seed,False)
        order=np.argsort(-scores,kind="stable")
        index=np.searchsorted(np.cumsum(weight[order])/n,ALPHA)
        if not 1<=index<n-1:raise ValueError("Tail threshold outside importance sample")
        # Strict inequality excludes an entire tied score, including for a pure Poisson count.
        initial=float(scores[order[index]])
        # At production precision refine the tail with a second sampler which
        # draws from the exact null conditional on a local threshold crossing.
        if n>=15000:
            from excursion import estimate
            lower=initial-.15
            for j in range(5):
                refined=estimate(self,lumi,lower,min(n,18000),seed+8001+j,quantile=ALPHA*.997)
                if refined is not None:return refined
                lower-=.3
            raise ValueError("Could not bracket the null tail with local excursions")
        return initial

    def local_null(self,lumi,threshold,theta,penalty):
        b=lumi*self.b[self.anchor]
        if theta[0]==0:
            k=np.arange(int(poisson.isf(1e-15,b[1]))+1)
            exact=float(poisson.pmf(k,b[1]) @ (k*theta[1]-penalty>threshold))
        else:
            k=np.arange(int(poisson.isf(1e-15,b[1]))+1)
            ng=np.maximum(0,np.floor((threshold+penalty-theta[1]*k)/theta[0]).astype(int)+1)
            # Correct the leading integer when cancellation at the strict boundary matters.
            ng+=(ng*theta[0]+k*theta[1]-penalty<=threshold)
            ng-=((ng>0)&((ng-1)*theta[0]+k*theta[1]-penalty>threshold))
            exact=float(poisson.pmf(k,b[1]) @ poisson.sf(ng-1,b[0]))
        return exact

    def crossing(self,target,n,seed):
        local=self.local_cross(target,ALPHA)
        bound=self.local_cross(target,ALPHA/len(self.mass))
        l=(local+bound)/2
        history=[]
        b=self.b[self.anchor];s=self.true[self.anchor]
        for it in range(12):
            count=n if it else max(3000,n//3)
            threshold=self.cutoff(l,count,seed)
            sb,_=self.ensemble(l,count,seed+1,True)
            power=float(np.mean(sb>threshold))
            dp=math.sqrt(power*(1-power)/count)
            history.append((l,power,dp,threshold))
            if it and abs(target-power)<max(.006,2*dp):break
            # Smooth approximation to the local power derivative guides the
            # search. Check the final result on an independent ensemble below.
            slope=norm.pdf(norm.ppf(np.clip(power,.02,.98)))*3/max(l,.1)
            delta=np.clip((target-power)/slope,-.15*l,.15*l)
            if self.channel=="fourlepton" and it:
                above=[h[0] for h in history if h[1]>=target]
                below=[h[0] for h in history if h[1]<target]
                if above and below:
                    l=.5*(min(above)+max(x for x in below if x<min(above))) if any(x<min(above) for x in below) else l+delta
                else:l+=delta
            else:l+=delta
            l=max(.01,l)
        else:
            # Integer counts can jump over the requested power. Use the closest
            # tested exposure on the sufficient side and publish its achieved power.
            above=[h for h in history if h[1]>=target]
            if above:l,power,dp,threshold=min(above,key=lambda h:abs(h[1]-target))
            else:l,power,dp,threshold=history[-1]
        if n>=15000 and self.channel!="fourlepton":
            # Freeze the discovery power with a larger, independent design
            # ensemble. The validation streams below never enter this choice.
            for attempt in range(4):
                probe,_=self.ensemble(l,3*n,seed+23501,True)
                probabil=float(np.mean(probe>threshold))
                err=math.sqrt(probabil*(1-probabil)/len(probe))
                history.append((l,probabil,err,threshold))
                if abs(target-probabil)<=max(.0025,1.4*err) or attempt==3:break
                slope=norm.pdf(norm.ppf(np.clip(probabil,.02,.98)))*2.8/l
                l+=np.clip((target-probabil)/slope,-.06*l,.06*l)
                threshold=self.cutoff(l,n,seed)
        validate,w,at125,theta,penalty=self.ensemble(l,2*n,seed+2,False,local_check=True)
        x=(validate>threshold)*w
        alpha=x.mean();dalpha=x.std(ddof=1)/np.sqrt(len(x))
        sig,_=self.ensemble(l,2*n,seed+3,True)
        power=float((sig>threshold).mean()); dp=math.sqrt(power*(1-power)/len(sig))
        # Check the sampled true-mass tail against a direct independent sum
        # over both Poisson laws, for the exact same strict inequality.
        exact=self.local_null(l,threshold,theta,penalty)
        pl=w*(at125>threshold)
        local_est=float(pl.mean()); local_se=float(pl.std(ddof=1)/np.sqrt(len(pl)))
        if abs(exact-local_est)>6*local_se+1e-13:raise ValueError("Importance sampling failed analytic local cross-check")
        return dict(power_requested=target,global_luminosity_fb_inv=l,global_design_months=1.2*l,
                    checked_power=power,checked_power_mc_se=dp,checked_global_p=alpha,
                    checked_global_p_mc_se=dalpha,local_fb_inv=local,local_design_months=1.2*local,
                    sufficient_bonferroni_fb_inv=bound,score_threshold=threshold,
                    anchor_null_exact=exact,anchor_null_sampled=local_est,anchor_null_se=local_se,
                    calendar=calendar(l),history=history)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scenario",choices=SCENARIOS,required=True)
    p.add_argument("--channel",choices=["diphoton","fourlepton","combined"],required=True)
    p.add_argument("--toys",type=int,default=16000)
    p.add_argument("--seed",type=int,default=890450)
    p.add_argument("--output",type=Path)
    a=p.parse_args()
    if a.toys<2000:p.error("Use at least 2000 toys for each calibration")
    model=Search(a.channel,a.scenario)
    results=[model.crossing(q,a.toys,a.seed+100*i) for i,q in enumerate((.5,.9))]
    path=a.output or HERE/(a.scenario+"-"+a.channel+".json")
    record=dict(conditional=True,scenario=a.scenario,channel=a.channel,range_gev=[model.mass[0],model.mass[-1]],
                fourlepton_release=(('200k quark prefix and five non-EW rare prompt sources' if audited_prefix(a.scenario) else 'full source release') if a.channel!='diphoton' else None),
                toys=a.toys,seed=a.seed,scan_input_sha256=model.fingerprint(),reference_signal_fb=model.true[model.anchor].tolist(),
                reference_background_fb=model.b[model.anchor].tolist(),
                components=[dict(name=c["name"],window_gev=c["edges"][[c["lo"][model.anchor],c["hi"][model.anchor]]].tolist(),
                                 signed_negative_rate_fb=c["clipped_fb"]) for c in model.comp],crossings=results)
    path.write_text(json.dumps(record,indent=2,allow_nan=False)+"\n")
    print(path,[(r["global_luminosity_fb_inv"],r["checked_power"],r["checked_global_p"]) for r in results],flush=True)


if __name__=="__main__":main()
