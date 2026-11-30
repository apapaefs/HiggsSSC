"""Build the numerical historical-selection summary from the calibrated search files."""
import argparse
import json
from pathlib import Path

from inputs import HERE


def read(path):
    return json.loads(path.read_text())


def pair(values,digits=2):
    return ' / '.join(f'{value:.{digits}f}' for value in values)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results',type=Path,required=True);p.add_argument('--scenario',required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();d=a.results
    full=a.scenario=='simulated'
    weighted=a.scenario=='simulated_ew_weighted'
    n_prompt=8 if full or weighted else 5
    joint=read(d/('simultaneous-backgrounds.json' if full else 'simultaneous.json'))
    scheduled_path='scheduled-looks-ew.json' if weighted and (d/'scheduled-looks-ew.json').exists() else 'scheduled-looks.json'
    scheduled=read(d/scheduled_path)
    notes=['# Historical-selection discovery estimates','',
           f'The search uses the full three quark-initiated four-lepton streams at 40 TeV, the gluon-initiated continuum, seven Higgs production modes and {n_prompt} rare prompt four-lepton samples. The true Higgs mass is 125 GeV. The photon search tests 80–160 GeV and the lepton search tests 110–160 GeV in 0.5 GeV steps.']
    if weighted:notes[-1]+=' Three non-Higgs electroweak four-lepton plus two-jet samples use explicit full-matrix-element importance weights, target-colour showers and the same detector reconstruction. Their source covariance enters the Monte Carlo stress test.'
    if weighted:
        notes+=['','An independent direct fixed-order integration of the loose true-mass region from 116 to 134 GeV gives a substantially smaller central value than matrix-element importance sampling. The finite integration and effective weight counts leave this discrepancy unresolved. Recalibrating the full EW template at zero and four times its nominal value measures the impact of this uncertainty on the discovery calculation. The largest accepted shower in the 110–160 GeV EW projection contributes about 59% of its rate and reconstructs at 157 GeV. [EW source covariance and direct comparisons](ew-profile.json) · [Coherent photon and EW null test](ew-photon-common-threshold.json)']
    if not full and not weighted:notes[-1]+=' This checkpoint includes ttZ, WWZ, WZZ and the two disjoint ZZZ samples. The three electroweak four-lepton plus two-jet samples are pending in this calculation.'
    notes+=['','| Channel | Fixed mass 50% / 90% [fb⁻¹] | Global 50% / 90% [fb⁻¹] | Global 50% / 90% [design months] |','|---|---:|---:|---:|']
    for label,ch in [('Diphotons','diphoton'),('Four leptons','fourlepton'),('Combined','combined')]:
        suffix='' if ch=='fourlepton' else '-sideband-scan'
        rec=read(d/(a.scenario+'-'+ch+suffix+'.json'))['crossings']
        notes.append(f"| {label} | {pair(z['local_fb_inv'] for z in rec)} | {pair(z['global_luminosity_fb_inv'] for z in rec)} | {pair(z['global_design_months'] for z in rec)} |")
    notes+=['','The nominal photon calculation estimates its normalization from the two sidebands. The continuum and lepton shapes use the indicated simulation. Design months assume 10 fb⁻¹ per year. The local values treat the mass as known. The global values calibrate the entire search before injecting a 125 GeV signal. [Complete tables](discovery-summary.csv)','',
            '| Combined test | Sufficient global 50% / 90% [fb⁻¹] | Design months |','|---|---:|---:|']
    if weighted:
        ew=read(d/'ew-null-intervals.json')
        protected=[r['tests'] for r in ew['protected_including_photon_HF_EW_and_instrumental']]
    else:protected=[r['conditional_sufficient'] for r in joint['results']]
    for name,tests in zip(['Photon transfer, electroweak range and unrestricted heavy flavour' if weighted else 'Photon transfer envelope and unrestricted heavy flavour','Also allowing instrumental electrons'],protected):
        t=[k for k in tests if k['mass_hypotheses']>1]
        notes.append(f"| {name} | {pair(k['luminosity_fb_inv'] for k in t)} | {pair(k['design_months'] for k in t)} |")
    if weighted:
        phot=read(d/(a.scenario+'-combined-coherent-shapes.json'))['robust_crossings']
        combined=read(d/'ew-photon-common-threshold.json')['robust_crossings']
        ewonly=read(d/'ew-null-audit.json')['coherent_EW_null_calibrated_crossings']
        four=read(d/'ew-fourlepton-matched-score.json')['crossings_matched']
        notes+=['','| Fixed combined statistic and null alternatives | Global 50% / 90% [fb⁻¹] |','|---|---:|',
                '| 21 photon spectra, nominal electroweak background | '+pair(r['global_fb_inv'] for r in phot)+' |',
                '| 11 electroweak spectra, nominal photon continuum | '+pair(r['global_fb_inv'] for r in ewonly)+' |',
                '| 21 photon and 11 electroweak spectra together | '+pair(r['global_fb_inv'] for r in combined)+' |',
                '', 'These finite-family values use central other prompt backgrounds and zero heavy flavour and instrumentals. With the original four-lepton-only score held fixed, the 11 EW alternatives require '+pair(r['protected']['sufficient_luminosity_fb_inv'] for r in four)+' fb⁻¹. The matched nominal comparison gives '+pair(r['nominal']['sufficient_luminosity_fb_inv'] for r in four)+' fb⁻¹. Sparse lepton counts yield discrete rejection regions. [Matched score and common luminosity grid](ew-fourlepton-matched-score.json)']
    jfile='simultaneous-backgrounds.json' if full else 'simultaneous.json'
    cap=joint['electron_stress']['conservative_sum_fb']
    notes+=['',f'The protected tests use their measured upper photon transfer at every mass and the observed empty heavy-flavour controls. Their false-positive bound covers repetitions of the independent auxiliary simulation and collision data together. Their power is computed for nominal prompt signal and backgrounds, with zero instrumental and heavy-flavour yields. At 125 GeV the instrumental electron upper rate is {cap:.3f} fb in the three flavour windows, conditional on the GEM jet-to-electron transfer, the two visible momentum assignments and the range of pair correlations. The source Monte Carlo variation and its covariance are tabulated separately. [Joint calculation]({jfile}) · [Muon and conversion opportunities](instrumental-sweep.json)','',
            'The mock calendar uses 4 July and 13 December of 2003–2006 with a 16-day analysis lag. Every scheduled examination uses the accumulated collision data. The false-positive probability is controlled jointly over all 1,288 mass and calendar opportunities. The table gives the first projected seminar at which the probability of identifying the true mass reaches the indicated value. The 2006 exposure repeats the 2005 daily activity pattern at design luminosity.','',
            '| Schedule, allowing instrumental electrons | 50% discovery | 90% discovery |','|---|---|---|']
    for row in scheduled['results']:
        if row['instrumental']=='zero':continue
        dates=[next((x['seminar'] for x in row['opportunities'] if x['probability_discovery_by_seminar']>=t),'beyond 2006') for t in (.5,.9)]
        notes.append('| '+' | '.join([{'lhc_like':'LHC-like','ssc_plan':'Slower SSC'}[row['schedule']],*dates])+' |')
    figdir='simulated-figures/' if full else ''
    notes+=['',f'[Scheduled announcement probabilities]({scheduled_path}) · [Discovery power with background uncertainties]({figdir}uncertainty-power.pdf) · [Nominal discovery-power and local-probability curves]({figdir}sideband-discovery-probability.pdf)','',
           'Reproduce the estimates from the repository root with the following command.','',
           '~~~sh',
           ('python3 discovery/historical/reach/reproduce.py --suite all --jobs 4 --output /tmp/ssc-historical-reach' if full else
            'python3 discovery/historical/reach/prefix_replay.py '+('--weighted-ew' if weighted else '--full-quarks')+' --jobs 4 --output /tmp/ssc-full-quark-check'),
           '~~~','']
    a.output.write_text('\n'.join(notes))


if __name__=='__main__':main()
