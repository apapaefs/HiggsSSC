"""Calibrate one combined test over the photon and lepton continuum alternatives together."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import hashlib
from pathlib import Path

import numpy as np

from ew_null_audit import SCOPE,VARIATIONS
from scan import Search
from inputs import HIST
from shape_scan import alternatives,closure,guard,solve
from sideband_scan import SidebandScan


def sources():
    nominal=SidebandScan('combined',SCOPE)
    cases=[nominal]+[Search('combined','simulated_ew_'+v) for v in VARIATIONS]
    shapes=[[c['b'] for c in m.comp if c['idx']==1] for m in cases]
    upper=np.max(shapes,axis=0)
    rows=closure();gamma,_=alternatives(nominal,rows)
    guard(nominal,rows,gamma,None)
    def digest(array):
        return hashlib.sha256(np.round(np.asarray(array,dtype='<f8'),10).tobytes()).hexdigest()
    paths=['diphoton/background-variations.npz','diphoton/sidebands.csv','diphoton/signal-spectra.csv',
           'fourlepton/archive-spectra.json','fourlepton/gem-signal.json','fourlepton_controls/spectra-importance.json',
           'fourlepton_controls/importance-candidates.npz']
    manifest=dict(raw_sha256={path:hashlib.sha256((HIST/path).read_bytes()).hexdigest() for path in paths},
                  photon_shape_sha256={k:digest(y) for k,y in gamma.items()},
                  ew_shape_sha256={name:digest(y) for name,y in zip(['nominal',*VARIATIONS],shapes)},
                  upper_lepton_cell_sha256=digest(upper),discovery_score_weights_sha256=digest(nominal.weights))
    return nominal,shapes,upper,gamma,manifest


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--results',type=Path,required=True);p.add_argument('--output-directory',type=Path)
    p.add_argument('--toys',type=int,default=16000);p.add_argument('--jobs',type=int,choices=(1,2),default=1)
    a=p.parse_args();d=a.results;out=a.output_directory or d;out.mkdir(parents=True,exist_ok=True);nominal,shapes,upper,gamma,manifest=sources()
    if np.any(np.array(shapes)>upper) or np.any(nominal.weights[:,2]<0):
        raise ValueError('Lepton fine-bin stochastic domination is unavailable')
    models={key:dict(gamma_background=value,lepton_background=upper) for key,value in gamma.items()}
    reference=json.loads((d/(SCOPE+'-combined-sideband-scan.json')).read_text())
    jobs=[(nominal,r['power_requested'],models,1.2*r['global_luminosity_fb_inv'],a.toys,879191+1000*i)
          for i,r in enumerate(reference['crossings'])]
    if a.jobs==1:robust=[solve(*args) for args in jobs]
    else:
        with ProcessPoolExecutor(a.jobs) as pool:
            workers=[pool.submit(solve,*args) for args in jobs];robust=[w.result() for w in workers]
    output=dict(scenario=SCOPE,input_fingerprints=manifest,photon_spectra=list(gamma),ew_spectra=['nominal',*VARIATIONS],
                upper_lepton_cell_rates_fb=upper.tolist(),toy_count=a.toys,robust_crossings=robust,
                interpretation='A single score is frozen using the photon sideband guard and nominal lepton weights. For each of the 21 photon spectra its null tail is calibrated with the lepton mean in every individual mass and flavour cell at the maximum of eleven EW models. All lepton weights are nonnegative, so decreasing any cell rate cannot increase the global rejection probability. This controls the product of those photon and EW families to the precision of the tail calibration. Other prompt lepton rates are nominal; heavy flavour and instrumentals are zero. Alternative power uses the physical nominal simulation.')
    (out/'ew-photon-common-threshold.json').write_text(json.dumps(output,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':main()
