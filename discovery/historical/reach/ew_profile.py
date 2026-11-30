"""Profile finite electroweak importance statistics and compare with independent direct showers."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from ew_covariance import components
from inputs import HIST,fourlepton_files
from scan import Search


def profile(lumi,b,s,e,var,hard):
    """Single-window diagnostic with a moment-matched auxiliary likelihood."""
    if e<=0:return None
    neff=e*e/var if var>0 else None
    rho=np.sqrt(max(0,hard))/e
    def nll(par):
        logu,z=par
        u=np.exp(logu);mean=b-e+e*np.exp(logu+rho*z);obs=b+s
        loss=lumi*(mean-obs+obs*np.log(obs/mean))
        return loss+(neff*(u-1-logu) if neff is not None else 0.)+.5*z*z
    opt=minimize(nll,[0.,0.],bounds=[(-12,12) if neff is not None else (0,0),(-8,8)],method='L-BFGS-B')
    if not opt.success:raise ValueError(f'Unconverged EW profile: {opt.message}')
    return dict(local_q0=2*opt.fun,effective_count=neff,profiled_event_weight_scale=float(np.exp(opt.x[0])),
                hard_normalization_pull=float(opt.x[1]))


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',required=True,type=Path)
    a=p.parse_args();scenario='simulated_ew_weighted';model=Search('combined',scenario)
    _,path=fourlepton_files(scenario);pack=json.loads(path.read_text())
    signal,cov,hard,by_source=components(pack)
    direct_path=HIST/'fourlepton_controls/spectra.json'
    canonical=json.loads(direct_path.read_text())
    ds=[x for x in canonical['prompt_samples'] if x['generation']['name'].startswith('ew4ljj')]
    anchor=model.anchor;leps=[c for c in model.comp if c['idx']==1]
    masks=np.concatenate([c['mask'] for c in leps],axis=1)
    ewmean=masks@signal
    eventvar=np.sum((masks@cov)*masks,axis=1)
    hardvar=np.sum((masks@hard)*masks,axis=1)
    rows=[]
    for i,m in enumerate(model.mass):
        if m<110:continue
        e=ewmean[i];v=eventvar[i];h=hardvar[i]
        rows.append(dict(mass_gev=m,ew_fb=e,source_se_fb=np.sqrt(max(0.,v)),shared_integration_se_fb=np.sqrt(max(0.,h)),
                         contribution_fb={k:float(masks[i]@y) for k,y in by_source.items()},
                         effective_sources=e*e/v if v>0 else None,
                         q0_at_3fb=profile(3.,model.b[i,1],model.ref[i,1],e,v,h)))
    direct=[]
    for r in ds:
        name=r['generation']['name'];summed=dict(r['rates_fb'])
        weight=sum(y for j,y in summed.items() if masks[anchor,j])
        variance=sum(v*(1 if i==j else 2) for i,j,v in r['source_covariance_fb2'] if masks[anchor,i] and masks[anchor,j])
        imp=next(x for x in pack['prompt_samples'] if x['generation']['name']==name)
        vimp=sum(v*(1 if i==j else 2) for i,j,v in imp['source_covariance_fb2'] if masks[anchor,i] and masks[anchor,j])
        for nuisance in pack['shared_normalizations']:
            delta=sum(v for i,v in nuisance['derivatives_fb'].get(name,[]) if masks[anchor,i])
            vimp+=delta*delta
        mean=masks[anchor]@by_source[name]
        direct.append(dict(sample=name,direct_fb=weight,direct_mc_se_fb=np.sqrt(max(0.,variance)),
                      importance_fb=mean,importance_mc_and_hard_se_fb=np.sqrt(max(0.,vimp)),
                      difference_in_combined_errors=(weight-mean)/np.sqrt(variance+vimp) if variance+vimp>0 else None))
    record=dict(weighted_input_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),scope=pack['scope'],
                available_direct_input_sha256=hashlib.sha256(direct_path.read_bytes()).hexdigest(),
                independent_direct_categories_available=[r['generation']['name'] for r in ds],
                number_shared_proposal_integrals=len(pack['shared_normalizations']),mass_windows=rows,
                direct_shower_checks_at_125=direct,event_source_coverage=[dict(sample=k,hard_integrals=
                    [n['id'] for n in pack['shared_normalizations'] if k in n['derivatives_fb']]) for k in by_source],
                interpretation='The per-mass, four-lepton-only Asimov diagnostic assumes all other background rates fixed. The source-weight moment-matched auxiliary likelihood assigns effective count (sum w)^2 / Var(sum w) to an independent rate scale. The separate Gaussian nuisance propagates the shared hard-integration derivatives. A mass window with zero EW yield has unconstrained unobserved tails in this diagnostic. The alternate global scans propagate full source and common integration covariance coherently, along either the 125 GeV windows or the 110–120 and 130–160 GeV sidebands. Forward importance weights and finite effective event counts do not define exact Poisson control observations.')
    a.output.write_text(json.dumps(record,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':main()
