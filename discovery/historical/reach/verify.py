"""Validate released search inputs, per-mass rates, power and rare-tail calibration."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from scan import ALPHA,HERE,HIST,Search


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--write-hashes',action='store_true');a=p.parse_args()
    files=set();nr=0
    central=['gem/signal-runs.json.gz','gem/reference.csv','gem/mass-response.csv','diphoton/signal-spectra.csv','diphoton/rare-spectra.csv']
    for path in sorted(HERE.glob('*.json')):
        j=json.loads(path.read_text())
        if 'crossings' not in j:continue
        m=Search(j['channel'],j['scenario']); nr+=1
        if 'scan_input_sha256' in j and j['scan_input_sha256']!=m.fingerprint():
            raise ValueError(f'{path.name} used a different full mass spectrum')
        np.testing.assert_allclose(j['reference_signal_fb'],m.true[m.anchor],rtol=1e-10,atol=1e-12)
        np.testing.assert_allclose(j['reference_background_fb'],m.b[m.anchor],rtol=1e-10,atol=1e-12)
        if j['scenario'] in ('simulated_theory_low','simulated_theory_high'):files.add('reach/shared-ggf.json')
        if j['scenario'] in ('simulated_lhc_response','simulated_lhc_penalty'):files.add('reach/lhc-response.json')
        if j['scenario']=='simulated_modern_templates':files.update(['diphoton/mass-templates.json','diphoton/mode-rates.json'])
        if j['scenario']=='simulated_bbh':files.add('diphoton/bbh/acceptance.json')
        if j['scenario'] in ('simulated_electron_fakes','simulated_correlated_fakes'):files.add('fourlepton_controls/fake-shapes.json')
        if j['scenario']=='simulated_native_ggf':
            files.update(['../published/results.json','../gem_signal/inputs/mode_rates.json'])
        if j.get('treatment')=='photon_on_off_scan':
            from sideband_power import OnOff
            np.testing.assert_allclose(j['reference_gamma_on_side_fb'],OnOff(j['channel'],j['scenario']).bb)
        if j['channel']!='fourlepton':
            files.update(central)
            if j['scenario']=='gem_direct_response' or j['scenario']=='gem_signal_response':files.add('gem/comparison.csv')
            if j['scenario']=='gem_pointing':files.add('gem/signal-runs.json.gz')
            if j['scenario'].startswith('simulated'):files.add('diphoton/background-variations.npz')
        if j['channel']!='diphoton':
            files.update(['fourlepton/archive-spectra.json','fourlepton/gem-signal.json'])
            if j['scenario'].startswith('simulated') and j['scenario']!='simulated_continuum4l':
                files.add('fourlepton_controls/spectra.json')
        for r in j['crossings']:
            if r['checked_global_p']>ALPHA+5*r['checked_global_p_mc_se']:raise ValueError(f'Null tail above nominal size in {path.name}')
            if abs(r['anchor_null_exact']-r['anchor_null_sampled'])>6*r['anchor_null_se']+1e-13:raise ValueError(f'Incorrect fixed-mass tail in {path.name}')
    for path in HERE.glob("*-coherent-shapes.json"):
        j=json.loads(path.read_text())
        for row in j['robust_crossings']:
            for name,v in row['null_checks'].items():
                if v['probability']>1.025*ALPHA+5*v['mc_se']:
                    raise ValueError(f'Coherent null above the declared size in {path.name}, {name}')
            if abs(row['checked_power']-row['target'])>max(.018,5*row['power_mc_se']):
                raise ValueError(f'Power misses the requested crossing in {path.name}')
        files.update(['diphoton/sidebands.csv','diphoton/background-variations.npz'])
    if (HERE/'simultaneous-backgrounds.json').exists():
        files.update(['diphoton/signal-covariance.npz','fourlepton/hf.json','fourlepton_controls/fake-shapes.json','fourlepton_controls/fake-candidates.npz','fourlepton_controls/tracker.json','diphoton/sidebands.json'])
    if not nr:raise ValueError('No reach files present')
    files.add('reach/ssc-mock-luminosity.csv')
    data=''.join(f'{hashlib.sha256((HIST/f).read_bytes()).hexdigest()}  {f}\n' for f in sorted(files))
    out=HERE/'inputs.sha256'
    if a.write_hashes:out.write_text(data)
    elif out.read_text()!=data:raise ValueError('Statistical input manifest differs; regenerate and audit the affected results')
    print(f'{nr} search outputs verified against {len(files)} input files.')


if __name__=='__main__':main()
