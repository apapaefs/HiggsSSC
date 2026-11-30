"""Verify or regenerate the published finite-statistics SSC historical search benchmark."""
import argparse
import hashlib
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import subprocess
import sys

from inputs import HERE,HIST,fourlepton_files
from scan import ALPHA,Search

CENTRAL='simulated_prefix'
VARIATIONS=('simulated_modern_templates','simulated_fake_stress','simulated_born_mixture','simulated_cone',
            'simulated_sdc_background','simulated_correlated_fakes','simulated_theory_low','simulated_theory_high',
            'simulated_lhc_response','simulated_lhc_penalty','simulated_mixed_zz','simulated_ggf_only',
            'simulated_native_ggf','simulated_bbh','gem','gem_legacy_photon_rate','gem_4e_response','gem_pointing')


def commands(folder,central=CENTRAL):
    out=[]
    for channel in ('diphoton','fourlepton','combined'):
        out.append(('scan.py',central,channel,folder/(central+'-'+channel+'.json')))
    spectrum_variants=('simulated_ew_peak_up','simulated_ew_peak_down','simulated_ew_tail_up','simulated_ew_tail_down','simulated_ew_jet15','simulated_ew_jet20','simulated_ew_leading_zero','simulated_ew_leading_x4','simulated_ew_rate_zero','simulated_ew_rate_x4')
    variations=VARIATIONS+spectrum_variants if central=='simulated_ew_weighted' else VARIATIONS
    if central=='simulated_ew_weighted':
        for rate in ('simulated_ew_rate_zero','simulated_ew_rate_x4'):
            out.append(('scan.py',rate,'fourlepton',folder/(rate+'-fourlepton.json')))
    for scenario,channels in [(central,('diphoton','combined'))]+[(x,('combined',)) for x in variations]:
        for channel in channels:
            out.append(('sideband_scan.py',scenario,channel,folder/(scenario+'-'+channel+'-sideband-scan.json')))
    return out


def run(cmd):
    subprocess.run([sys.executable,str(HERE/cmd[0]),*map(str,cmd[1:])],check=True)


def verify(folder,central=CENTRAL):
    _,prompt=fourlepton_files(central)
    origins=json.loads(prompt.read_text())
    weighted=central=='simulated_ew_weighted'
    if len(origins['prompt_samples'])!=(8 if weighted else 5) or len(origins['pending_samples'])!=(0 if weighted else 3):
        raise ValueError('Changed prompt coverage')
    if central==CENTRAL:
        archive=json.loads((HIST/'fourlepton/archive-prefix200k.json').read_text())
        fraction=[r for r in archive['samples'] if r.get('prefix')]
        if len(fraction)!=3 or any(r['evaluated_shower_entries']!=200000 for r in fraction):
            raise ValueError('Expected exactly three 200,000-event quark prefixes')
    else:
        archive=json.loads((HIST/'fourlepton/archive-spectra.json').read_text())
        quarks=[r for r in archive['samples'] if r['sample'].startswith('bkg_qq_')]
        if len(quarks)!=3 or any(r['shower_entries']<900000 or r.get('prefix') for r in quarks):
            raise ValueError('Expected the full three quark-continuum streams')
    for _,scenario,channel,file in commands(folder,central):
        record=json.loads(file.read_text());model=Search(channel,scenario)
        if record['scan_input_sha256']!=model.fingerprint():raise ValueError(f'Input changed in {file}')
        for c in record['crossings']:
            if c['checked_global_p']>ALPHA+5*c['checked_global_p_mc_se']:
                raise ValueError(f'Global null mismatch in {file}')
            if abs(c['checked_power']-c['power_requested'])>max(.02,5*c['checked_power_mc_se']):
                raise ValueError(f'Injected power mismatch in {file}')
    for required in ('joint-profile.json','independent-tail.json','simultaneous.json','auxiliary.json',
                     'combined-shape-and-HF.json',central+'-combined-coherent-shapes.json',
                     'sideband-discovery-probability.pdf','sideband-local-probabilities.csv',
                     'sideband-discovery-power.csv','discovery-summary.csv','scheduled-looks.json','instrumental-sweep.json','uncertainty-power.pdf','uncertainty-power.csv'):
        if not (folder/required).exists():raise FileNotFoundError(folder/required)
    shapes=json.loads((folder/(central+'-combined-coherent-shapes.json')).read_text())
    for crossing in shapes['robust_crossings']:
        if abs(crossing['checked_power']-crossing['target'])>max(.018,5*crossing['power_mc_se']):
            raise ValueError('Coherent shape power check failed')
        for v in crossing['null_checks'].values():
            if v['probability']>1.025*ALPHA+5*v['mc_se']:raise ValueError('Coherent shape global null check failed')
    for row in json.loads((folder/'scheduled-looks.json').read_text())['results']:
        values=[look['probability_discovery_by_seminar'] for look in row['opportunities']]
        if len(values)!=8 or any(b<a for a,b in zip(values,values[1:])):raise ValueError('Invalid cumulative discovery probability')
    joint=json.loads((folder/'simultaneous.json').read_text())
    if len(joint['mass_grid'])!=161:raise ValueError('Incomplete joint mass grid')
    if weighted:
        audit=json.loads((folder/'ew-profile.json').read_text())
        if audit['weighted_input_sha256']!=hashlib.sha256(prompt.read_bytes()).hexdigest():
            raise ValueError('Weighted EW diagnostic was calculated on different source events')
        if len(audit['mass_windows'])!=101 or audit['number_shared_proposal_integrals']!=len(origins['shared_normalizations']):
            raise ValueError('Incomplete mass-dependent EW covariance diagnostics')
        if any(min(r['ew_fb'],r['source_se_fb'],r['shared_integration_se_fb'])<0 for r in audit['mass_windows']):
            raise ValueError('Unphysical weighted EW moment')
        joint_shapes=json.loads((folder/'ew-photon-common-threshold.json').read_text())
        from ew_joint_shapes import sources
        _,_,upper,gamma,manifest=sources()
        if (joint_shapes['input_fingerprints']!=manifest or joint_shapes['upper_lepton_cell_rates_fb']!=upper.tolist()
                or set(joint_shapes['photon_spectra'])!=set(gamma)):
            raise ValueError('Changed physical sources or spectra in the joint calibration')
        null_ew=json.loads((folder/'ew-null-audit.json').read_text())
        expected=set(manifest['ew_shape_sha256'])
        if (len(joint_shapes['photon_spectra'])!=21 or set(joint_shapes['ew_spectra'])!=expected or
                set(null_ew['ew_spectra'])!={'central',*(s for s in expected if s!='nominal')} or len(expected)!=11):
            raise ValueError('Incomplete jointly calibrated EW and photon shape alternatives')
        lepton=json.loads((folder/'ew-fourlepton-common-threshold.json').read_text())
        if len(lepton['ew_spectra'])!=11 or lepton['mass_hypotheses']!=101:raise ValueError('Incomplete lepton-only test')
        for t in lepton['robust_crossings']:
            v=t['independent_upper_null_check']
            if v['probability']>1.025*ALPHA+5*v['mc_se']:raise ValueError('Incorrect robust 4-lepton global size')
        matched=json.loads((folder/'ew-fourlepton-matched-score.json').read_text())
        for r in matched['crossings_matched']:
            if r['protected']['checked_power']<r['target'] or any(q['protected_threshold']<q['nominal_threshold'] for q in r['matched_grid']):
                raise ValueError('Inconsistent matched lepton threshold/power')
        date_ew=json.loads((folder/'scheduled-looks-ew.json').read_text())
        if date_ew['ew_extra_interval_at_125_fb']<=0:raise ValueError('Repeated-look EW interval is absent')
        for r in joint_shapes['robust_crossings']+null_ew['coherent_EW_null_calibrated_crossings']:
            if abs(r['checked_power']-r['target'])>max(.018,5*r['power_mc_se']):raise ValueError('Failed combined EW power validation')
            if any(q['probability']>1.025*ALPHA+5*q['mc_se'] for q in r['null_checks'].values()):
                raise ValueError('EW/photon common threshold has incorrect size')
        if not (folder/'tracker-power.json').exists():raise ValueError('Missing calibrated tracker comparison')
    for r in joint['results']+joint['peak_mc_variations']:
        for t in r['conditional_sufficient']:
            if t['achieved_power']<t['target_power']-1e-7:
                raise ValueError('Numerical conditional power below target')
    print(f'{len(commands(folder,central))} calibrated searches and their background-control products verified.')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path)
    coverage=p.add_mutually_exclusive_group()
    coverage.add_argument('--weighted-ew',action='store_true',help='Full quark and eight prompt sources using the validated three electroweak importance samples')
    coverage.add_argument('--full-quarks',action='store_true',help='Use the full three quark continua with the same five frozen rare prompt sources')
    p.add_argument('--jobs',type=int,default=2)
    p.add_argument('--verify',action='store_true')
    a=p.parse_args()
    central='simulated_ew_weighted' if a.weighted_ew else ('simulated_full_qq' if a.full_quarks else CENTRAL)
    stage={'simulated_prefix':'prefix-200k','simulated_full_qq':'full-qq-five-prompt','simulated_ew_weighted':'full-qq-weighted-ew'}
    folder=(a.output or HERE/stage[central]).resolve()
    os.environ['SSC_AUDITED_PREFIX']='1' if central==CENTRAL else '0'
    os.environ['SSC_FIVE_PROMPT']='0' if a.weighted_ew else '1'
    os.environ['SSC_WEIGHTED_EW']='1' if a.weighted_ew else '0'
    if a.verify:
        verify(folder,central);return
    folder.mkdir(parents=True,exist_ok=True)
    parallel=[[exe,'--scenario',scenario,'--channel',channel,'--output',out] for exe,scenario,channel,out in commands(folder,central)]
    parallel.extend([['profile.py','--scenario',central,'--output',folder/'joint-profile.json'],
                     ['simultaneous.py','--scenario',central,'--output',folder/'simultaneous.json'],
                     ['auxiliary_power.py','--scenario',central,'--output',folder/'auxiliary.json'],
                     ['sideband_shape.py','--channel','combined','--scenario',central,'--output',folder/'combined-shape-and-HF.json']])
    with ThreadPoolExecutor(max_workers=a.jobs) as pool:list(pool.map(run,parallel))
    nominal=folder/(central+'-combined-sideband-scan.json')
    second=[['tracker_power.py','--joint',folder/'simultaneous.json','--output',folder/'tracker-power.json'],
            ['shape_scan.py','--channel','combined','--scenario',central,'--jobs',str(min(a.jobs,2)),'--nominal-result',nominal,
             '--output',folder/(central+'-combined-coherent-shapes.json')],
            ['excursion.py',*[f for _,s,_,f in commands(folder,central) if s==central],'--output',folder/'independent-tail.json'],
            ['instrumental_sweep.py','--scenario',central,'--joint',folder/'simultaneous.json','--output',folder/'instrumental-sweep.json'],
            ['scheduled_looks.py','--scenario',central,'--joint',folder/'simultaneous.json','--output',folder/'scheduled-looks.json']]
    if a.weighted_ew:
        second.append(['ew_profile.py','--output',folder/'ew-profile.json'])
        second.append(['ew_null_audit.py','--results',folder,'--jobs',str(min(a.jobs,2))])
        second.append(['ew_joint_shapes.py','--results',folder,'--jobs',str(min(a.jobs,2))])
        second.append(['ew_fourlepton.py','--output',folder/'ew-fourlepton-common-threshold.json','--jobs',str(min(a.jobs,2))])
        second.append(['ew_fourlepton_matched.py','--output',folder/'ew-fourlepton-matched-score.json','--jobs',str(min(a.jobs,2))])
    with ThreadPoolExecutor(max_workers=a.jobs) as pool:list(pool.map(run,second))
    if a.weighted_ew:run(['scheduled_looks.py','--scenario',central,'--joint',folder/'simultaneous.json',
                          '--ew-interval',folder/'ew-null-intervals.json','--output',folder/'scheduled-looks-ew.json'])
    run(['summary.py','--scenario',central,'--results',folder,'--output',folder])
    run(['uncertainty_plot.py','--scenario',central,'--joint',folder/'simultaneous.json','--power-table',folder/'sideband-discovery-power.csv','--output',folder/'uncertainty-power.pdf'])
    run(['report.py','--results',folder,'--output',folder])
    if central!=CENTRAL:run(['release_note.py','--results',folder,'--scenario',central,'--output',folder/'README.md'])
    verify(folder,central)


if __name__=='__main__':main()
