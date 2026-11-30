"""Calibrate a mass scan with independent Poisson sidebands for the diphoton normalization."""
import argparse
from inputs import audited_prefix
import json
from pathlib import Path

import numpy as np
from scipy.special import logsumexp
from scipy.stats import poisson

from scan import ALPHA, HERE, SCENARIOS, Search
from sideband_power import OnOff


class SidebandScan(Search):
    """Each local photon likelihood conditions on the count in its window plus sidebands."""

    def __init__(self, channel, scenario):
        super().__init__(channel,scenario)
        g=self.comp[0]
        edges=g["edges"]
        lo,hi=g["lo"],g["hi"]
        def nearest(m):
            return np.argmin(np.abs(np.clip(m[:,None],edges[0],edges[-1])-edges),axis=1)
        self.intervals=[(nearest(self.mass-15),nearest(edges[lo]-2)),
                        (nearest(edges[hi]+2),nearest(self.mass+15))]
        cdf=np.r_[0.,np.cumsum(g["b"])]
        side=sum(cdf[b]-cdf[a] for a,b in self.intervals)
        self.side_mask=sum(((edges[:-1]>=edges[a,None])&(edges[:-1]<edges[b,None])).astype(int)
                           for a,b in self.intervals)
        if np.any(self.side_mask*g["mask"]) or np.max(self.side_mask)>1:
            raise ValueError("Overlap between mass window and sidebands")
        bg=g["bw"]
        sig=self.ref[:,0]
        side_anchor=self.side_mask[self.anchor].astype(bool)
        leakage=g["s"][side_anchor].sum()/g["sw"][self.anchor]
        p0=bg/(bg+side)
        p1=(bg+sig)/(bg+side+sig*(1+leakage))
        if not (np.all((0<p0)&(p0<p1)&(p1<1)) and np.all(side>0)):
            raise ValueError("Nonpositive rates in photon sideband windows")
        self.group_rates=np.column_stack([bg,side,self.b[:,1]])
        self.weights=np.column_stack([np.log(p1/p0),np.log((1-p1)/(1-p0)),self.llr[:,1]])
        self.onoff=OnOff(channel,scenario)

    def local_cross(self,target,alpha):
        return self.onoff.exposure(target,alpha)["luminosity_fb_inv"]

    def conditional_coefficients(self,theta):
        if getattr(self,"guard_condition_on_total",False):
            p=self.group_rates[:,0]/(self.group_rates[:,0]+self.group_rates[:,1])
            # Conditional mgf at the worst allowed fraction. This subtracts
            # the normalization using the *observed* photon total in each toy.
            h=np.logaddexp(np.log(p)+theta[:,0],np.log1p(-p)+theta[:,1])
            theta[:,:2]-=h[:,None]
        return theta

    def ensemble(self,lumi,n,seed,alternative,tilt=True,local_check=False):
        mu=lumi*self.group_rates
        low=np.zeros(len(self.mass));high=np.full(len(self.mass),96.)
        def divergence(theta):
            exp=np.exp(np.clip(theta,-100,100))
            return (mu*(exp*(theta-1)+1)).sum(axis=1)
        while np.any(divergence(high[:,None]*self.weights)<16.5):
            high*=2
        for _ in range(48):
            t=(low+high)/2
            theta=t[:,None]*self.weights
            above=divergence(theta)>=16.5
            high=np.where(above,t,high)
            low=np.where(above,low,t)
        theta=self.conditional_coefficients(theta)
        delta=np.expm1(theta)
        penalty=(mu*delta).sum(axis=1)
        rng=np.random.default_rng(seed)
        all_scores=[];all_weights=[];local=[]
        for offset in range(0,n,256):
            batch=min(n-offset,256)
            index=rng.integers(len(self.mass),size=batch)
            loglr=np.broadcast_to(-penalty,(batch,len(self.mass))).copy()
            for c in self.comp:
                photon=c["idx"]==0
                wi=0 if photon else 2
                if alternative:
                    means=np.broadcast_to(lumi*(c["b"]+c["s"]),(batch,len(c["b"])))
                elif tilt:
                    mult=1+delta[index,wi,None]*c["mask"][index]
                    if photon:
                        mult+=delta[index,1,None]*self.side_mask[index]
                    means=lumi*c["b"]*mult
                else:
                    means=np.broadcast_to(lumi*c["b"],(batch,len(c["b"])))
                cum=np.pad(rng.poisson(means).cumsum(axis=1),((0,0),(1,0)))
                loglr+=(cum[:,c["hi"]]-cum[:,c["lo"]])*theta[:,wi]
                if photon:
                    side=sum(cum[:,b]-cum[:,a] for a,b in self.intervals)
                    loglr+=side*theta[:,1]
            all_scores.extend(loglr.max(axis=1))
            if local_check:local.extend(loglr[:,self.anchor])
            if not alternative and tilt:
                all_weights.extend(np.exp(np.log(len(self.mass))-logsumexp(loglr,axis=1)))
        out=(np.asarray(all_scores),np.asarray(all_weights))
        return (*out,np.asarray(local),theta[self.anchor],penalty[self.anchor]) if local_check else out

    def local_null(self,lumi,threshold,theta,penalty):
        return self.tail(lumi*self.group_rates[self.anchor],threshold,theta,penalty)

    @staticmethod
    def tail(mu,threshold,theta,penalty):
        def support(mean):
            return np.arange(max(0,int(poisson.ppf(1e-15,mean))),int(poisson.isf(1e-15,mean))+1)
        off=support(mu[1])[:,None]
        lep=support(mu[2])
        rest=off*theta[1]+lep*theta[2]-penalty
        cut=np.maximum(0,np.floor((threshold-rest)/theta[0]).astype(int)+1)
        cut+=(cut*theta[0]+rest<=threshold)
        cut-=((cut>0)&((cut-1)*theta[0]+rest>threshold))
        return float(poisson.pmf(off[:,0],mu[1]) @ poisson.sf(cut-1,mu[0]) @ poisson.pmf(lep,mu[2]))

    def local_median_curve(self,lumi,n=16000,seed=28035):
        # Use common simulated alternative spectra to find the median score at
        # every mass. The null probability for each median is an exact sum.
        rng=np.random.default_rng(seed)
        chunks=[]
        for start in range(0,n,256):
            batch=min(256,n-start)
            score=np.zeros((batch,len(self.mass)))
            for c in self.comp:
                cells=rng.poisson(lumi*(c["s"]+c["b"]),size=(batch,len(c["b"])))
                cum=np.pad(cells.cumsum(axis=1),((0,0),(1,0)))
                on=cum[:,c["hi"]]-cum[:,c["lo"]]
                if c["idx"]==0:
                    off=sum(cum[:,b]-cum[:,a] for a,b in self.intervals)
                    score+=on*self.weights[:,0]+off*self.weights[:,1]
                else:score+=on*self.weights[:,2]
            chunks.append(score)
        med=np.quantile(np.concatenate(chunks),.5,axis=0,method="inverted_cdf")
        return [self.tail(lumi*b,np.nextafter(m,-np.inf),w,0.) for b,m,w in zip(self.group_rates,med,self.weights)]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scenario",choices=SCENARIOS,default="simulated")
    p.add_argument("--channel",choices=("diphoton","combined"),required=True)
    p.add_argument("--toys",type=int,default=20000)
    p.add_argument("--seed",type=int,default=791301)
    p.add_argument("--output",type=Path)
    a=p.parse_args()
    if a.toys<2000:p.error("At least 2,000 toys are required for a tail calibration.")
    m=SidebandScan(a.channel,a.scenario)
    results=[m.crossing(q,a.toys,a.seed+100*i) for i,q in enumerate((.5,.9))]
    record=dict(treatment="photon_on_off_scan",scenario=a.scenario,channel=a.channel,
                range_gev=[m.mass[0],m.mass[-1]],fourlepton_release=(('200k quark prefix and five non-EW rare prompt sources' if audited_prefix(a.scenario) else 'full source release') if a.channel!='diphoton' else None),
                toys=a.toys,seed=a.seed,scan_input_sha256=m.fingerprint(),
                reference_signal_fb=m.true[m.anchor].tolist(),reference_background_fb=m.b[m.anchor].tolist(),
                reference_gamma_on_side_fb=m.onoff.bb.tolist(),crossings=results)
    path=a.output or HERE/(a.scenario+"-"+a.channel+"-sideband-scan.json")
    path.write_text(json.dumps(record,indent=2,allow_nan=False)+"\n")
    print(path,[(r["global_luminosity_fb_inv"],r["checked_power"],r["checked_global_p"]) for r in results],flush=True)


if __name__=="__main__":
    main()
