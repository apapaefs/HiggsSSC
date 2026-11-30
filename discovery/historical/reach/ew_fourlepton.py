"""Global four-lepton discovery probabilities at one threshold covering the eleven EW spectra."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np

from ew_null_audit import SCOPE,VARIATIONS
from excursion import estimate
from scan import Search


def protected_model():
    model=Search('fourlepton',SCOPE);variants={'central':[c['b'].copy() for c in model.comp]}
    for name in VARIATIONS:
        variant=Search('fourlepton','simulated_ew_'+name)
        variants[name]=[c['b'] for c in variant.comp]
    upper=np.max(list(variants.values()),axis=0)
    for c,high in zip(model.comp,upper):
        # Collision power uses the nominal signal plus *nominal* prompt rates.
        # The upper array defines only the fixed test and its null.
        c['s']=c['s']+c['b']-high
        c['b']=high
        if np.min(c['s']+c['b'])<0:raise ValueError('Invalid injected lepton spectrum')
        c['sw']=c['mask']@c['s'];c['bw']=c['mask']@c['b']
    model.b[:,1]=sum(c['bw'] for c in model.comp);model.true[:,1]=sum(c['sw'] for c in model.comp)
    model.llr=np.log1p(np.divide(model.ref,model.b,out=np.zeros_like(model.b),where=model.b>0))
    if np.any(model.llr<0):raise ValueError('Lepton statistic cannot use negative weights with this bound')
    return model,variants


def solve(power,toys,seed):
    model,variants=protected_model()
    row=model.crossing(power,toys,seed)
    checks={name:estimate(model,row['global_luminosity_fb_inv'],row['score_threshold'],15000,840871+i,
                          lepton_background=v) for i,(name,v) in enumerate(variants.items())}
    verify=estimate(model,row['global_luminosity_fb_inv'],row['score_threshold'],20000,849380)
    output={**row,'alternative_null_checks':checks,'independent_upper_null_check':verify}
    return output


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',required=True,type=Path)
    p.add_argument('--jobs',type=int,choices=(1,2),default=1);p.add_argument('--toys',type=int,default=40000)
    a=p.parse_args()
    args=[(t,a.toys,777311+100*j) for j,t in enumerate((.5,.9))]
    if a.jobs==1:rows=[solve(*config) for config in args]
    else:
        with ProcessPoolExecutor(a.jobs) as pool:
            f=[pool.submit(solve,*c) for c in args];rows=[k.result() for k in f]
    model,variants=protected_model()
    result=dict(scenario=SCOPE,channel='fourlepton',ew_spectra=list(variants),
                mass_hypotheses=len(model.mass),true_mass_gev=125,template_sha256=model.fingerprint(),
                robust_crossings=rows,scope='A single four-lepton score is calibrated on the upper envelope of eleven EW alternatives in each individual mass/flavour bin. Its positive event weights make the upper Poisson null stochastically dominate each alternative globally. At each exposure there is one threshold over 101 masses. Power is measured using the nominal prompt continuum and nominal signal; the known other prompt rates and zero heavy flavour and instrumental contributions are assumed. The broad heavy-flavour or fake envelopes require separate controls.')
    a.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':main()
