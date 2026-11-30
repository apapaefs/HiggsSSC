"""Check the same global statistic against coherent EW mass-tail and finite-weight alternatives."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np

from auxiliary_power import effective_exposure
from ew_covariance import dominant_source
from excursion import estimate
from inputs import HERE,HIST,fourlepton_files
from scan import ALPHA,Search
from shape_scan import solve
from sideband_power import OnOff
from sideband_scan import SidebandScan
from simultaneous import optimized

SCOPE='simulated_ew_weighted'
VARIATIONS=('peak_up','peak_down','tail_up','tail_down','jet15','jet20','leading_zero','leading_x4','rate_zero','rate_x4')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results',type=Path,required=True);p.add_argument('--output-directory',type=Path)
    p.add_argument('--jobs',type=int,choices=(1,2),default=1)
    p.add_argument('--toys',type=int,default=12000)
    a=p.parse_args();d=a.results;out=a.output_directory or d;out.mkdir(parents=True,exist_ok=True)
    nominal=SidebandScan('combined',SCOPE)
    cases={'central':nominal}
    for variation in VARIATIONS:cases[variation]=Search('combined','simulated_ew_'+variation)
    spectra={name:dict(lepton_background=[c['b'] for c in m.comp if c['idx']==1]) for name,m in cases.items()}
    record=json.loads((d/(SCOPE+'-combined-sideband-scan.json')).read_text())
    limits=np.array([m.b[:,1] for m in cases.values()])
    low,high=limits.min(axis=0),limits.max(axis=0)
    mask=nominal.mass>=110
    spread=(high-low)/np.maximum(nominal.b[:,1],1e-9)
    largest=np.flatnonzero(mask)[np.argmax(spread[mask])]
    details=dict(largest_relative_window_span=spread[largest],mass_gev=nominal.mass[largest],
                 total_lepton_rates_fb={key:m.b[largest,1] for key,m in cases.items()})
    _,pack=fourlepton_files(SCOPE);_,dominant=dominant_source(json.loads(pack.read_text()))
    original=[]
    for j,row in enumerate(record['crossings']):
        tests={name:estimate(nominal,row['global_luminosity_fb_inv'],row['score_threshold'],
                             7000,460071+100*j+i,**prop) for i,(name,prop) in enumerate(spectra.items())}
        original.append(dict(target=row['power_requested'],original_threshold=row['score_threshold'],
                             original_luminosity_fb_inv=row['global_luminosity_fb_inv'],null_checks=tests))
    joint=json.loads((d/'simultaneous.json').read_text())
    model=OnOff('combined',SCOPE);anchor=model.model.anchor
    baseline=model.b4+model.s4
    model.b4=low[anchor];model.s4=baseline-low[anchor]
    es=effective_exposure(HIST/'fourlepton/hf.json')
    extra=high[anchor]-low[anchor]
    controls=[dict(instrumental=r['instrumental'],
                   tests=optimized(model,SCOPE,es,joint['photon_null_transfer']['fraction_ceiling'],
                                   r['instrumental_upper_fb']+extra,[(len(nominal.mass),p) for p in (.5,.9)]))
              for r in joint['results']]
    output=dict(ew_spectra=['central',*VARIATIONS],leading_source=dominant,largest_shift=details,nominal_threshold_on_alternative_ew=original,
        lepton_prompt_minimum_fb=low.tolist(),lepton_prompt_maximum_fb=high.tolist(),masses_gev=nominal.mass.tolist(),
        protected_including_photon_HF_EW_and_instrumental=controls,
        scope='Same nominal floating-sideband score is evaluated in each alternate EW null. The uniform combined bounds cover the full envelope of the listed mass-dependent EW rate intervals, photon transfer envelope and empty heavy-flavour observations. They assume the simulated physical signal and nominal true prompt rates. The effective-source and leading-event stresses illustrate the unresolved high-mass tail and carry no coverage interpretation for ungenerated events.')
    path=out/'ew-null-audit.json'
    pre=out/'ew-null-intervals.json'
    pre.write_text(json.dumps(output,indent=2,allow_nan=False)+'\n')
    jobs=[(nominal,r['power_requested'],spectra,r['global_luminosity_fb_inv'],a.toys,193781+i*1000)
          for i,r in enumerate(record['crossings'])]
    if a.jobs==1:robust=[solve(*case) for case in jobs]
    else:
        with ProcessPoolExecutor(a.jobs) as pool:
            workers=[pool.submit(solve,*case) for case in jobs]
            robust=[w.result() for w in workers]
    output['coherent_EW_null_calibrated_crossings']=robust
    path.write_text(json.dumps(output,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':main()
