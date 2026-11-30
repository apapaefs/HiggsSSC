"""Regenerate the released conditional searches from a checkout and compact inputs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import sys

HERE=Path(__file__).resolve().parent
RUNS={
    'gem':('diphoton','fourlepton','combined'),
    'gem_fake_stress':('diphoton','combined'),
    'gem_signal_response':('diphoton','combined'),
    'gem_direct_response':('diphoton','combined'),
    'gem_4e_response':('combined',),
    'gem_legacy_photon_rate':('diphoton','combined'),
    'gem_pointing':('diphoton','combined'),
    'gem_vertex':('diphoton','combined'),
    'simulated':('diphoton','fourlepton','combined'),
    'simulated_fake_stress':('diphoton','combined'),
    'simulated_born_mixture':('diphoton','combined'),
    'simulated_ggf_only':('combined',),
    'simulated_theory_low':('combined',),
    'simulated_theory_high':('combined',),
    'simulated_native_ggf':('combined',),
    'simulated_bbh':('diphoton','combined'),
    'simulated_cone':('diphoton','combined'),
    'simulated_modern_templates':('diphoton','combined'),
    'simulated_sdc_background':('fourlepton','combined'),
    'simulated_continuum4l':('combined',),
    'simulated_mixed_zz':('combined',),
    'simulated_lhc_response':('combined',),
    'simulated_lhc_penalty':('combined',),
    'simulated_electron_fakes':('combined',),
    'simulated_correlated_fakes':('fourlepton','combined'),
}


def run(cmd):
    subprocess.run([sys.executable,*map(str,cmd)],check=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--suite',choices=('gem','simulated','all'),default='all')
    p.add_argument('--output',type=Path,required=True);p.add_argument('--jobs',type=int,default=1)
    p.add_argument('--toys',type=int,default=20000);p.add_argument('--power-toys',type=int,default=5000)
    a=p.parse_args()
    if a.jobs<1:p.error('Choose at least one worker')
    a.output.mkdir(parents=True,exist_ok=True)
    commands=[]
    for scenario,channels in RUNS.items():
        if a.suite!='all' and not scenario.startswith(a.suite):continue
        for channel in channels:
            target=a.output/(scenario+'-'+channel+'.json')
            commands.append([HERE/'scan.py','--scenario',scenario,'--channel',channel,'--toys',a.toys,'--output',target])
    suites=['gem','simulated'] if a.suite=='all' else [a.suite]
    for scenario in suites:
        for channel in ('diphoton','combined'):
            target=a.output/(scenario+'-'+channel+'-sideband.json')
            commands.append([HERE/'sideband_scan.py','--scenario',scenario,'--channel',channel,'--toys',a.toys,
                             '--output',a.output/(scenario+'-'+channel+'-sideband-scan.json')])
            commands.append([HERE/'sideband_power.py','--scenario',scenario,'--channel',channel,'--output',target])
    for scenario,channels in RUNS.items():
        if scenario in ('simulated','gem') or scenario.split('_')[0] not in suites:continue
        for channel in channels:
            if channel!='fourlepton':
                commands.append([HERE/'sideband_scan.py','--scenario',scenario,'--channel',channel,'--toys',a.toys,
                                 '--output',a.output/(scenario+'-'+channel+'-sideband-scan.json')])
    with ThreadPoolExecutor(max_workers=a.jobs) as pool:list(pool.map(run,commands))
    control=HERE.parent/'fourlepton/hf.json';prompt=HERE.parent/'fourlepton_controls/spectra.json'
    for scenario in suites:
        run([HERE/'auxiliary_power.py','--scenario',scenario,'--output',a.output/(scenario+'-auxiliary.json')])
    if 'simulated' in suites:
        run([HERE/'simultaneous.py','--output',a.output/'simultaneous-backgrounds.json'])
        run([HERE/'tracker_power.py','--joint',a.output/'simultaneous-backgrounds.json','--output',a.output/'tracker-power.json'])
        run([HERE/'instrumental_sweep.py','--joint',a.output/'simultaneous-backgrounds.json','--output',a.output/'instrumental-sweep.json'])
        run([HERE/'scheduled_looks.py','--joint',a.output/'simultaneous-backgrounds.json','--output',a.output/'scheduled-looks.json'])
        run([HERE/'profile.py','--output',a.output/'joint-profile.json'])
        for channel in ('diphoton','combined'):
            run([HERE/'shape_scan.py','--channel',channel,'--jobs',str(min(a.jobs,2)),'--nominal-result',a.output/('simulated-'+channel+'-sideband-scan.json'),
                 '--output',a.output/('simulated-'+channel+'-coherent-shapes.json')])
        for channel in ('diphoton','combined'):
            run([HERE/'sideband_shape.py','--channel',channel,'--output',a.output/('simulated-'+channel+'-shape-envelope.json')])
    if 'gem' in suites:run([HERE/'bounds.py',control,'--scenario','gem','--output',a.output/'heavy-flavour-bound.json'])
    if 'simulated' in suites:run([HERE/'bounds.py',control,'--scenario','simulated','--prompt-control',prompt,'--output',a.output/'simulated-control-bound.json'])

    central=[]
    for scenario in suites:
        for ch in ('diphoton','fourlepton','combined'):
            central.append(a.output/(scenario+'-'+ch+'.json'))
            if ch!='fourlepton':central.append(a.output/(scenario+'-'+ch+'-sideband-scan.json'))
    run([HERE/'excursion.py',*central,'--output',a.output/'independent-tail.json'])
    if 'simulated' in suites:run([HERE/'plot_transfer.py','--table',a.output/'simulated-diphoton-coherent-shapes.csv','--output',a.output/'sideband-closure.pdf'])
    for scenario in suites:
        directory=a.output if scenario=='gem' else a.output/'simulated-figures'
        run([HERE/'summary.py','--results',a.output,'--output',directory,'--scenario',scenario,'--power-toys',a.power_toys])
    if 'simulated' in suites:
        run([HERE/'uncertainty_plot.py','--joint',a.output/'simultaneous-backgrounds.json','--power-table',a.output/'simulated-figures/sideband-discovery-power.csv','--output',a.output/'simulated-figures/uncertainty-power.pdf'])
    run([HERE/'report.py','--results',a.output,'--output',a.output])
    if 'simulated' in suites:run([HERE/'release_note.py','--results',a.output,'--scenario','simulated','--output',a.output/'results.md'])


if __name__=='__main__':main()
