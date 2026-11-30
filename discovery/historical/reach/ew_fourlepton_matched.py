"""Calibrate the unchanged nominal lepton score with matched injections on a common luminosity grid."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np

from ew_fourlepton import protected_model
from ew_null_audit import SCOPE,VARIATIONS
from excursion import estimate
from inputs import calendar
from scan import ALPHA,Search


def threshold(model,upper,lumi,seed,n):
    floor=13.
    for offset in range(7):
        p=estimate(model,lumi,floor,1800,seed+offset,lepton_background=upper)['probability']
        if 1.2*ALPHA<p<4.*ALPHA:break
        floor+=np.clip(.85*np.log(max(p,1e-100)/(2.1*ALPHA)),-3,4)
    for attempt in range(4):
        cut=estimate(model,lumi,floor,n,seed+30+attempt,quantile=.985*ALPHA,lepton_background=upper)
        if cut is not None:return cut+1e-10*max(1.,abs(cut))
        floor-=.55
    raise ValueError('Unbracketed sparse lepton threshold')


def match(target,seed):
    model=Search('fourlepton',SCOPE);upper,_=protected_model()
    upper_rates=[c['b'] for c in upper.comp]
    central_rates=[c['b'] for c in model.comp]
    results={}
    def point(lumi):
        lumi=round(float(lumi),4)
        if lumi in results:return
        a=threshold(model,central_rates,lumi,seed,18000)
        b=max(a,threshold(model,upper_rates,lumi,seed,18000))
        values,_=model.ensemble(lumi,52000,seed+400,True)
        probability=[float(np.mean(values>v)) for v in (a,b)]
        results[lumi]=dict(luminosity_fb_inv=lumi,nominal_threshold=a,protected_threshold=b,
                           nominal_power=probability[0],protected_power=probability[1])
    low,high=((4.80,6.8) if target==.5 else (8.55,11.55))
    for lumi in np.arange(low,high+.001,.15):
        point(lumi)
        if results[round(float(lumi),4)]['protected_power']>=target+.003:break
    for label in ('nominal','protected'):
        ceiling=next((l for l,q in sorted(results.items()) if q[label+'_power']>=target+.001),None)
        if ceiling is None:raise ValueError('Power grid does not bracket the requested discovery rate')
        for lumi in np.arange(ceiling-.15,ceiling+.011,.0125):point(lumi)
    outputs={}
    for label,rates in [('nominal',central_rates),('protected',upper_rates)]:
        candidates=[(l,q) for l,q in sorted(results.items()) if q[label+'_power']>=target+.001]
        for l,q in candidates:
            cut=q[label+'_threshold']
            sample,_=model.ensemble(l,140000,seed+994,True)
            power=float(np.mean(sample>cut))
            if power<target:continue
            check=estimate(model,l,cut,35000,seed+721,lepton_background=rates)
            if check['probability']>ALPHA+2.5*check['mc_se']:continue
            allchecks={}
            if label=='protected':
                for i,case in enumerate(['central',*VARIATIONS]):
                    m=model if case=='central' else Search('fourlepton','simulated_ew_'+case)
                    allchecks[case]=estimate(model,l,cut,15000,seed+771+i,lepton_background=[c['b'] for c in m.comp])
            outputs[label]=dict(sufficient_luminosity_fb_inv=l,design_months=1.2*l,checked_power=power,
                power_mc_se=np.sqrt(power*(1-power)/len(sample)),common_score_threshold=cut,independent_null=check,
                alternative_nulls=allchecks,calendar=calendar(l,extend=True))
            break
        else:raise ValueError('No independently sufficient point')
    return dict(target=target,matched_grid=sorted(results.values(),key=lambda q:q['luminosity_fb_inv']),**outputs)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--jobs',type=int,choices=(1,2),default=1);a=p.parse_args()
    args=[(.5,771039),(.9,772039)]
    if a.jobs==1:rows=[match(*c) for c in args]
    else:
        with ProcessPoolExecutor(a.jobs) as pool:
            jobs=[pool.submit(match,*c) for c in args];rows=[f.result() for f in jobs]
    a.output.write_text(json.dumps(dict(scenario=SCOPE,channel='fourlepton',tested_masses=101,
        crossings_matched=rows,scope='The score is computed with the same nominal background and signal weights for both null calibrations at each luminosity. The alternative injections, seed, luminosity grid and decision rule at exact ties are shared. The protected cutoff is constrained to be at least the nominal cutoff and covers all eleven EW models via stochastic domination. The first independently sufficient tested exposure is reported to a grid precision of 0.0125 fb^-1 near the crossing. The integer-count rejection region can change discontinuously with exposure.'),indent=2,allow_nan=False)+'\n')


if __name__=='__main__':main()
