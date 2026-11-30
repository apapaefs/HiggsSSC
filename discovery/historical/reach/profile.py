"""Profile a joint 125 GeV on/off and three-flavour Poisson likelihood on Asimov data."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, minimize
from scipy.special import expit, logit, xlogy

from auxiliary_power import effective_exposure
from scan import HERE,HIST,Search
from inputs import fourlepton_files
from ew_covariance import shared_covariance
from sideband_power import OnOff
from sideband_shape import transfers


def inputs(scenario):
    model=Search("combined",scenario)
    j=model.anchor
    photon=OnOff("combined",scenario)
    t=transfers(photon)[0]
    logit_error=(t["mc_se"]+t["transfer_se"])/(photon.p0*(1-photon.p0))
    closure=json.loads((HIST/"diphoton/sidebands.json").read_text())
    absolute=max(r["absolute_plus_se"] for r in closure["at_125"] if r["scenario"]=="nominal")
    archive,prompt=fourlepton_files(scenario)
    arc=json.loads(archive.read_text());rare=json.loads(prompt.read_text())
    blocks=[c for c in model.comp if c["idx"]==1]
    nb=len(blocks[0]["b"])
    masks=np.concatenate([c["mask"][j] for c in blocks])
    transform=np.zeros((3,len(masks)))
    for i,c in enumerate(blocks):transform[i,i*nb:(i+1)*nb]=c['mask'][j]
    cov=transform@shared_covariance(rare)@transform.T
    for sample in [r for r in arc["samples"] if r["category"]=="irreducible"]+rare["prompt_samples"]:
        for k,l,w in sample["source_covariance_fb2"]:
            if masks[k] and masks[l]:
                cov[k//nb,l//nb]+=w
                if k!=l:cov[l//nb,k//nb]+=w
    b=np.array([c["bw"][j] for c in blocks])
    if np.any(b<=0):raise ValueError("Expected a positive irreducible yield in every flavour")
    return dict(gg_signal_fb=photon.sb.tolist(),gg_background_fb=photon.bb.tolist(),
        gg_logit_transfer_se=logit_error,spurious_absolute_plus_se=absolute,
        fourlepton_flavours=arc["flavours"],fourlepton_background_fb=b.tolist(),
        fourlepton_signal_fb=[c["sw"][j] for c in blocks],fourlepton_source_covariance_fb2=cov.tolist(),
        control_exposures_fb_inv=effective_exposure(HIST/"fourlepton/hf.json"))


def statistic(lumi,channel,data,allow_bias):
    """Twice the profiled null loss relative to the Asimov signal fit."""
    g=np.array(data["gg_background_fb"]);s=np.array(data["gg_signal_fb"])
    b=np.array(data["fourlepton_background_fb"]);h=np.array(data["fourlepton_signal_fb"])
    covariance=np.asarray(data["fourlepton_source_covariance_fb2"])
    eig,v=np.linalg.eigh(covariance/np.outer(b,b))
    if np.min(eig)<-1e-9:raise ValueError("Nonpositive lepton background covariance")
    modes=v*np.sqrt(np.maximum(eig,0.))
    tau=min(data["control_exposures_fb_inv"].values())
    prior=data["gg_logit_transfer_se"];delta=data["spurious_absolute_plus_se"] if allow_bias else 0.
    odds=logit(g[0]/sum(g))
    def dev(expected,predicted):
        return float(np.sum(predicted-expected+xlogy(expected,expected/predicted)))
    def loss(v):
        out=0.
        if channel!="fourlepton":
            p=expit(odds+v[1]*prior)
            pred=g.sum()*np.exp(v[0])*np.array([p,1-p])+v[2]*s
            out+=lumi*dev(g+s,pred)+.5*v[1]**2
        if channel!="diphoton":
            f=v[6:9]
            pred=b*np.exp(modes@v[3:6])+f
            out+=lumi*dev(b+h,pred)+.5*np.dot(v[3:6],v[3:6])+tau*f.sum()
        return out
    bounds=[(-5.,5.),(-8.,8.),(0.,delta)]+[(-8.,8.)]*3+[(0.,None)]*3
    best=minimize(loss,np.zeros(9),method="L-BFGS-B",bounds=bounds,
                  options=dict(ftol=2e-11,gtol=1e-7,maxiter=700,maxls=60))
    if not best.success:raise ValueError(best.message)
    return 2*best.fun


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,default=HERE/"joint-profile.json")
    p.add_argument("--scenario",default="simulated")
    a=p.parse_args()
    data=inputs(a.scenario);results=[]
    for channel in ("diphoton","fourlepton","combined"):
        for allow_bias in (False,True):
            if channel=="fourlepton" and allow_bias:continue
            L=1.
            while L<1000 and statistic(L,channel,data,allow_bias)<25:L*=2
            reach=None
            if statistic(L,channel,data,allow_bias)>=25:
                reach=brentq(lambda x:statistic(x,channel,data,allow_bias)-25,.0001,L)
            results.append(dict(channel=channel,allow_observed_closure_bias=allow_bias,
                q0_at_3fb=statistic(3.,channel,data,allow_bias),
                asimov_local_fb_inv=reach,design_months=1.2*reach if reach else None))
    a.output.write_text(json.dumps(dict(inputs=data,results=results,
        scope="Fixed-mass Asimov q0=25 diagnostic; exact sparse-count discovery power and the global null use separate calibrated tests."),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":main()
