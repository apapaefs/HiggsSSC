"""Sufficient exposures for a combined search with photon transfer and sparse lepton controls."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.stats import binom, poisson

from auxiliary_power import Auxiliary,effective_exposure
from inputs import HIST, HERE, calendar
from scan import ALPHA
from sideband_power import OnOff
from sideband_shape import transfers
from peak_statistics import peak_statistics,shift_model


def electron_limit(model,index=None,data=None):
    if data is None:data=json.loads((HIST/'fourlepton_controls/fake-shapes.json').read_text())
    if index is None:index=model.anchor
    nbin=len(data['mass_edges_gev'])-1
    mask=np.concatenate([next(c for c in model.comp if c['name']==flavour)['mask'][index]
                         for flavour in data['flavours']])
    if len(mask)!=nbin*len(data['flavours']):
        raise ValueError('Electron fake and four-lepton mass spectra have different binning')
    out={}
    for key,scenario in data['scenarios'].items():
        rate=sum(v for i,v in scenario['rates_fb'] if mask[i])
        variance=sum(v*(1 if i==j else 2) for i,j,v in scenario['source_covariance_fb2'] if mask[i] and mask[j])
        out[key]=dict(rate_fb=rate,mc_se_fb=np.sqrt(max(variance,0.)))
    # Taking the larger value separately for each sample also covers positive
    # linear mixtures of the tabulated visible-fraction and correlation models.
    sources=sorted({k.split('/')[0] for k in out})
    limits={sample:max(q['rate_fb']+q['mc_se_fb'] for k,q in out.items() if k.startswith(sample+'/'))
            for sample in sources}
    return dict(scenarios=out,upper_by_source_fb=limits,conservative_sum_fb=sum(limits.values()))


def lepton_score(k,lumi,b,s,tau,gmax):
    # For each integer k maximize P(k, empty controls) over 0<=g<=gmax
    # (instrumental rate) and every heavy-flavour rate f>=0. This pointwise
    # envelope dominates every member of the composite null.
    g=np.clip(k/lumi-b,0.,gmax)
    f=np.maximum(0.,k/(lumi+tau)-b-g)
    null=poisson.logpmf(k,lumi*(b+g+f))-tau*f
    return poisson.logpmf(k,lumi*(b+s))-null


class ConditionalJoint(Auxiliary):
    """Exact conditional size using an instrumental interval and empty controls."""
    def lepton_laws(self,lumi,alpha):
        tau=self.tau;b=self.b4;g=self.gmax
        r=lumi/(lumi+tau)
        # Beyond this cutoff the profiled-null tail is bounded geometrically,
        # since the unrestricted maximizing heavy-flavour rate is positive.
        nmax=max(int(np.ceil((lumi+tau)*(b+g))),int(np.ceil(
            (np.log(alpha*1e-4*(1-r))-tau*(b+g))/np.log(r))),
            int(poisson.isf(1e-15,lumi*(b+self.s4))))
        k=np.arange(nmax+1);score=lepton_score(k,lumi,b,self.s4,tau,g)
        log_alt=poisson.logpmf(k,lumi*(b+self.s4))
        upper_tail=np.exp(tau*(b+g)+(nmax+1)*np.log(r))/(1-r)
        return np.exp(log_alt-score),np.exp(log_alt),score,alpha-upper_tail


def optimized(model,scenario,es,p0,gmax,targets):
    test=ConditionalJoint('combined',scenario,es)
    test.bb=model.bb;test.sb=model.sb;test.s4=model.s4;test.b4=model.b4
    test.gmax=gmax;test.p0=p0;test.p1=model.p1
    test.wg=np.log((test.p1/(1-test.p1))/(p0/(1-p0)))
    rows=[]
    for n,power in targets:
        row=test.exposure(power,ALPHA/n)
        row['mass_hypotheses']=n
        row['calendar']=calendar(row['luminosity_fb_inv'],extend=True)
        rows.append(row)
    return rows


def sufficient(model,p0,tau,gmax,threshold,lumi):
    """Exact alternative probability for a conditional likelihood-ratio e-test."""
    p1=model.p1
    if p1<=p0:
        raise ValueError('The nominal photon signal falls inside the transfer envelope')
    a=np.log(p1/p0)
    b=np.log((1-p1)/(1-p0))
    alternative=lumi*(model.s4+model.b4)
    k=np.arange(int(poisson.isf(1e-13,alternative))+1)
    lepton=lepton_score(k,lumi,model.b4,model.s4,tau,gmax)
    mean=lumi*sum(model.bb+model.sb)
    N=np.arange(max(0,int(poisson.ppf(1e-12,mean))),int(poisson.isf(1e-12,mean))+1)
    # Omitted tails are positive, so the finite sum is conservative in power.
    cut=np.ceil((threshold-lepton[None,:]-N[:,None]*b)/(a-b)).astype(int)
    cut+=(cut*(a-b)+lepton[None,:]+N[:,None]*b<threshold)
    return float(poisson.pmf(N,mean)@binom.sf(cut-1,N[:,None],p1)@poisson.pmf(k,alternative))


def reach(model,p0,tau,gmax,hypotheses,power):
    level=np.log(hypotheses/ALPHA)
    def test(l):return sufficient(model,p0,tau,gmax,level,l)
    lo=.001;hi=1.
    while test(hi)<power:lo=hi;hi*=2
    root=brentq(lambda l:test(l)-power,lo,hi,xtol=.00008)
    lumi=root+.00012
    while test(lumi)<power:lumi+=.0002
    return dict(mass_hypotheses=hypotheses,power_requested=power,sufficient_luminosity_fb_inv=lumi,
                design_months=1.2*lumi,checked_power=test(lumi),calendar=calendar(lumi,extend=True))


def mass_grid(scenario):
    from shape_scan import alternatives,closure,guard
    from sideband_scan import SidebandScan
    model=SidebandScan('combined',scenario)
    fitted=closure();variants,_=alternatives(model,fitted)
    shape=guard(model,fitted,variants,None)
    data=json.loads((HIST/'fourlepton_controls/fake-shapes.json').read_text())
    rows=[]
    for i,mass in enumerate(model.mass):
        upper=shape[i]['upper_fraction']
        lep=electron_limit(model,i,data)['conservative_sum_fb'] if mass>=110 else 0.
        rows.append(dict(mass_gev=mass,photon_fraction_ceiling=upper,
                         photon_test_fraction=upper*np.exp(model.weights[i,0]),
                         fourlepton_template_signal_fb=model.ref[i,1],
                         fourlepton_prompt_fb=model.b[i,1],fourlepton_instrumental_upper_fb=lep))
    return rows


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--scenario',default='simulated')
    p.add_argument('--output',type=Path,default=HERE/'simultaneous-backgrounds.json')
    a=p.parse_args()
    model=OnOff('combined',a.scenario)
    rows=transfers(model)
    closure=json.loads((HIST/'diphoton/sidebands.json').read_text())['at_125']
    for r in rows:
        amax=max([q['absolute_plus_se'] for q in closure if q['scenario']==r['variant']]
                 or [q['absolute_plus_se'] for q in closure if q['scenario']=='nominal'])
        adjusted=(r['on_fb']+amax*model.sb[0])/(r['on_fb']+r['side_fb']+amax*sum(model.sb))
        r['fraction_ceiling']=max(adjusted,r['plus_one_se'])
    worst=max(rows,key=lambda r:r['fraction_ceiling'])
    es=effective_exposure(HIST/'fourlepton/hf.json')
    fake=electron_limit(model.model)
    results=[]
    for instrumental,gmax in [('zero',0.),('GEM electron transfer and maximal pair correlation',fake['conservative_sum_fb'])]:
        tests=[reach(model,worst['fraction_ceiling'],min(es.values()),gmax,n,target)
               for n in (1,len(model.model.mass)) for target in (.5,.9)]
        exact=optimized(model,a.scenario,es,worst['fraction_ceiling'],gmax,
                        [(n,p) for n in (1,len(model.model.mass)) for p in (.5,.9)])
        results.append(dict(instrumental=instrumental,instrumental_upper_fb=gmax,tests=tests,
                            conditional_sufficient=exact))
    cov=peak_statistics(model,a.scenario)
    shifts=[]
    for direction in (-1,1):
        changed=OnOff('combined',a.scenario)
        shift_model(changed,cov,direction)
        for name,gmax in [('zero',0.),('electron transfer envelope',fake['conservative_sum_fb'])]:
            values=[reach(changed,worst['fraction_ceiling'],min(es.values()),gmax,len(model.model.mass),power)
                    for power in (.5,.9)]
            shifts.append(dict(signal_standard_errors=direction,background_standard_errors=-direction,
                               instrumental=name,tests=values,
                               conditional_sufficient=optimized(changed,a.scenario,es,worst['fraction_ceiling'],gmax,
                                   [(len(model.model.mass),p) for p in (.5,.9)])))
    grid=mass_grid(a.scenario)
    anchor=grid[model.model.anchor]
    np.testing.assert_allclose([anchor['photon_fraction_ceiling'],anchor['fourlepton_instrumental_upper_fb']],
                               [worst['fraction_ceiling'],fake['conservative_sum_fb']])
    output=dict(scenario=a.scenario,mass_grid=grid,peak_mc_covariances=cov,peak_mc_variations=shifts,photon_null_transfer=worst,photon_signal_fraction=model.p1,
        lepton_signal_fb=model.s4,lepton_prompt_fb=model.b4,empty_control_exposures_fb_inv=es,
        electron_stress=fake,results=results,
        size='Joint sampling of the independent auxiliary simulation and the collision experiment controls the false-positive probability. At each mass the expected product of the guarded conditional photon likelihood ratio and the per-count lepton likelihood ratio, including the empty event controls, is at most one under the declared null. Markov and the union bound control any upward discovery in the scan. Power is a lower bound from the response at the true 125 GeV mass.',
        conditional_test='For each observed total photon count, order joint on-window photon and lepton counts by the likelihood ratio to their composite null probability envelope, and choose a threshold with conditional size at most alpha/M. Each mass has level alpha/M. The enumerated injected power at 125 GeV lower-bounds the full scanning test power.',
        power_truth='Nominal simulated physical signal and prompt background, zero instrumental and heavy-flavour contributions. Uniform null size across the selected photon-fraction envelope and any nonnegative heavy-flavour component. The electron stress additionally allows any instrumental rate up to the declared window limit, conditional on the GEM jet-to-electron transfer and tested visible fractions. Detector material and muon fake rates have no empirical transfer calibration here.')
    a.output.write_text(json.dumps(output,indent=2,allow_nan=False)+'\n')
    print(a.output,[(x['instrumental'],[round(t['sufficient_luminosity_fb_inv'],3) for t in x['tests']]) for x in results],flush=True)


if __name__=='__main__':main()
