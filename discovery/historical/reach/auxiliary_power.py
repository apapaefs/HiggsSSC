"""Exact-size sufficient luminosities allowing arbitrary Zbb and dileptonic top rates."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.stats import poisson

from scan import ALPHA,HERE,HIST,Search
from sideband_power import OnOff


def effective_exposure(path):
    data=json.loads(path.read_text())
    exposure={}
    for name,r in data["processes"].items():
        if r["windows_gev"]["(100, 170)"]["candidate_sources"]!=0:
            raise ValueError("This control likelihood requires the observed zero-candidate outcome")
        exposure[name]=r["generated"]/max(r["effective_cross_section_fb_range"])
    return exposure


class Auxiliary(OnOff):
    def __init__(self,channel,scenario,controls):
        self.channel=channel
        if channel=="combined":
            super().__init__(channel,scenario)
        else:
            self.model=Search(channel,scenario)
            self.b4=self.model.b[self.model.anchor,1]
            self.s4=self.model.true[self.model.anchor,1]
        self.tau=min(controls.values())

    def lepton_laws(self,lumi,alpha):
        # For each integer k, maximize the joint null probability of k observed
        # signal-region events and zero auxiliary candidates over fake rate f.
        # P(all controls empty) <= exp(-tau*f), also for binomial simulation.
        b=self.b4;tau=self.tau
        r=lumi/(lumi+tau)
        nmax=max(int(np.ceil((lumi+tau)*b)),int(np.ceil(
            (np.log(alpha*1e-4*(1-r))-tau*b)/np.log(r))),
            int(poisson.isf(1e-15,lumi*(b+self.s4))))
        k=np.arange(nmax+1)
        f=np.maximum(0,k/(lumi+tau)-b)
        log_null=poisson.logpmf(k,lumi*(b+f))-tau*f
        log_alt=poisson.logpmf(k,lumi*(b+self.s4))
        tail=np.exp(tau*b+(nmax+1)*np.log(r))/(1-r)
        return np.exp(log_null),np.exp(log_alt),log_alt-log_null,alpha-tail

    def power(self,lumi,alpha):
        if self.channel=="combined":
            return super().power(lumi,alpha)
        null,alt,score,size=self.lepton_laws(lumi,alpha)
        order=np.argsort(-score,kind="stable")
        return float(np.sum(alt[order][np.cumsum(null[order])<=size]))

    def exposure(self,target,alpha):
        if self.channel=="combined":
            return super().exposure(target,alpha)
        # In the composite null the four-lepton signal-shaped excess can be
        # reproduced by f=s4. With likelihood exp(-T*f) for empty auxiliary
        # counts, our size-controlled test has power at most alpha*exp(T*s4).
        ceiling=min(1.,float(np.exp(min(0.,np.log(alpha)+self.tau*self.s4))))
        if ceiling<target:
            return dict(target_power=target,luminosity_fb_inv=None,design_months=None,
                        empty_control_power_ceiling=ceiling,
                        reason="A signal-shaped heavy-flavour rate fits the unknown null")
        # Enumerate a fine exposure grid before interpolation because each
        # newly available integer rejection region can introduce a jump.
        last=.001
        for l in np.geomspace(.015,300,1200):
            if self.power(l,alpha)>=target:
                root=brentq(lambda v:self.power(v,alpha)-target,last,l,xtol=1e-5)
                for v in (root,root+.0001,l):
                    achieved=self.power(v,alpha)
                    if achieved>=target:
                        return dict(target_power=target,luminosity_fb_inv=v,design_months=1.2*v,achieved_power=achieved)
            last=l
        return dict(target_power=target,luminosity_fb_inv=None,design_months=None,
                    empty_control_power_ceiling=ceiling,lower_search_limit_fb_inv=300.)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scenario",default="simulated")
    p.add_argument("--controls",type=Path,default=HIST/"fourlepton/hf.json")
    p.add_argument("--output",type=Path)
    a=p.parse_args()
    es=effective_exposure(a.controls)
    rows=[];minimum=[]
    for ch in ("fourlepton","combined"):
        model=Auxiliary(ch,a.scenario,es)
        for m in (1,len(model.model.mass)):
            for target in (.5,.9):
                if ch=="fourlepton":
                    necessary=(np.log(target)-np.log(ALPHA/m))/model.s4
                    minimum.append(dict(mass_hypotheses=m,requested_power=target,
                        necessary_simulation_exposure_fb_inv=necessary,
                        factor_over_current_least_exposure=necessary/min(es.values())))
                row=model.exposure(target,ALPHA/m)
                rows.append(dict(channel=ch,mass_hypotheses=m,**row))
    output=a.output or HERE/(a.scenario+"-auxiliary.json")
    output.write_text(json.dumps(dict(scenario=a.scenario,control_exposure_fb_inv=es,
        power_truth="zero heavy-flavour contribution; other specified backgrounds at nominal prediction",
        size_scope="uniform in three nonnegative heavy-flavour rates and their shapes on the grid; rejection requires the three empty simulation controls",
        minimum_auxiliary_exposure=minimum,tests=rows),indent=2)+"\n")
    print(output,flush=True)


if __name__=="__main__":main()
