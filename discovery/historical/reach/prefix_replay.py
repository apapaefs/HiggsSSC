"""Verify or regenerate the published finite-statistics SSC historical search benchmark."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import subprocess
import sys

from inputs import HERE,HIST
from scan import ALPHA,Search

CENTRAL='simulated_prefix'
VARIATIONS=('simulated_modern_templates','simulated_fake_stress','simulated_born_mixture','simulated_cone',
            'simulated_sdc_background','simulated_correlated_fakes','simulated_theory_low','simulated_theory_high',
            'simulated_lhc_response','simulated_lhc_penalty','simulated_mixed_zz','simulated_ggf_only',
            'simulated_native_ggf','simulated_bbh','gem','gem_legacy_photon_rate','gem_4e_response','gem_pointing')


def commands(folder):
    out=[]
    for channel in ('diphoton','fourlepton','combined'):
        out.append(('scan.py',CENTRAL,channel,folder/(CENTRAL+'-'+channel+'.json')))
    for scenario,channels in [(CENTRAL,('diphoton','combined'))]+[(x,('combined',)) for x in VARIATIONS]:
        for channel in channels:
            out.append(('sideband_scan.py',scenario,channel,folder/(scenario+'-'+channel+'-sideband-scan.json')))
    return out


def run(cmd):
    subprocess.run([sys.executable,str(HERE/cmd[0]),*map(str,cmd[1:])],check=True)


def verify(folder):
    origins=json.loads((HERE/'prefix-200k/prompt.json').read_text())
    if len(origins['prompt_samples'])!=5 or len(origins['pending_samples'])!=3:raise ValueError('Changed prompt coverage')
    archive=json.loads((HIST/'fourlepton/archive-prefix200k.json').read_text())
    fraction=[r for r in archive['samples'] if r.get('prefix')]
    if len(fraction)!=3 or any(r['evaluated_shower_entries']!=200000 for r in fraction):
        raise ValueError('Expected exactly three 200,000-event quark prefixes')
    for _,scenario,channel,file in commands(folder):
        record=json.loads(file.read_text());model=Search(channel,scenario)
        if record['scan_input_sha256']!=model.fingerprint():raise ValueError(f'Input changed in {file}')
        for c in record['crossings']:
            if c['checked_global_p']>ALPHA+5*c['checked_global_p_mc_se']:
                raise ValueError(f'Global null mismatch in {file}')
            if abs(c['checked_power']-c['power_requested'])>max(.02,5*c['checked_power_mc_se']):
                raise ValueError(f'Injected power mismatch in {file}')
    for required in ('joint-profile.json','independent-tail.json','simultaneous.json','auxiliary.json',
                     'combined-shape-and-HF.json',CENTRAL+'-combined-coherent-shapes.json',
                     'sideband-discovery-probability.pdf','sideband-local-probabilities.csv',
                     'sideband-discovery-power.csv','discovery-summary.csv','scheduled-looks.json','instrumental-sweep.json','uncertainty-power.pdf','uncertainty-power.csv'):
        if not (folder/required).exists():raise FileNotFoundError(folder/required)
    shapes=json.loads((folder/(CENTRAL+'-combined-coherent-shapes.json')).read_text())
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
    for r in joint['results']+joint['peak_mc_variations']:
        for t in r['conditional_sufficient']:
            if t['achieved_power']<t['target_power']-1e-7:
                raise ValueError('Numerical conditional power below target')
    print(f'{len(commands(folder))} calibrated searches and their background-control products verified.')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,default=HERE/'prefix-200k')
    p.add_argument('--jobs',type=int,default=2)
    p.add_argument('--verify',action='store_true')
    a=p.parse_args();folder=a.output.resolve();os.environ['SSC_AUDITED_PREFIX']='1'
    if a.verify:
        verify(folder);return
    folder.mkdir(parents=True,exist_ok=True)
    parallel=[[exe,'--scenario',scenario,'--channel',channel,'--output',out] for exe,scenario,channel,out in commands(folder)]
    parallel.extend([['profile.py','--scenario',CENTRAL,'--output',folder/'joint-profile.json'],
                     ['simultaneous.py','--scenario',CENTRAL,'--output',folder/'simultaneous.json'],
                     ['auxiliary_power.py','--scenario',CENTRAL,'--output',folder/'auxiliary.json'],
                     ['sideband_shape.py','--channel','combined','--scenario',CENTRAL,'--output',folder/'combined-shape-and-HF.json']])
    with ThreadPoolExecutor(max_workers=a.jobs) as pool:list(pool.map(run,parallel))
    nominal=folder/(CENTRAL+'-combined-sideband-scan.json')
    second=[['shape_scan.py','--channel','combined','--scenario',CENTRAL,'--nominal-result',nominal,
             '--output',folder/(CENTRAL+'-combined-coherent-shapes.json')],
            ['excursion.py',*[f for _,s,_,f in commands(folder) if s==CENTRAL],'--output',folder/'independent-tail.json'],
            ['instrumental_sweep.py','--scenario',CENTRAL,'--joint',folder/'simultaneous.json','--output',folder/'instrumental-sweep.json'],
            ['scheduled_looks.py','--scenario',CENTRAL,'--joint',folder/'simultaneous.json','--output',folder/'scheduled-looks.json'],
            ['summary.py','--scenario',CENTRAL,'--results',folder,'--output',folder]]
    with ThreadPoolExecutor(max_workers=a.jobs) as pool:list(pool.map(run,second))
    run(['uncertainty_plot.py','--scenario',CENTRAL,'--joint',folder/'simultaneous.json','--power-table',folder/'sideband-discovery-power.csv','--output',folder/'uncertainty-power.pdf'])
    run(['report.py','--results',folder,'--output',folder]);verify(folder)


if __name__=='__main__':main()
