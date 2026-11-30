"""Prepare or audit the manuscript figures and numerical statements from a historical replay."""
import argparse
import csv
from datetime import date
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent
FIGURES={
    "historical-gem-diphoton":"gem/diphoton-mass",
    "historical-fourlepton":"fourlepton/benchmark",
    "historical-lhc-fakes":"lhc/jet-fakes",
    "historical-photon-mass-response":"diphoton/mass-response",
    "historical-photon-observables":"diphoton/diphoton-observables",
    "historical-modern-diphoton":"diphoton/diphoton-mass",
    "historical-sidebands":"diphoton/sideband-validation",
}


def macros(results, joint):
    numbers={}
    for prob,row in zip(('Median','Ninety'), sorted(results['crossings'],key=lambda r:r['power_requested'])):
        numbers['Hist'+prob]=row['global_luminosity_fb_inv']
        numbers['Hist'+prob+'Months']=row['global_design_months']
    for model in joint['results']:
        group='HF' if model['instrumental']=='zero' else 'Instrumental'
        for row in model['conditional_sufficient']:
            if row['mass_hypotheses']==161:
                key=group+('Median' if row['target_power']==.5 else 'Ninety')
                numbers[key]=row['luminosity_fb_inv']
                numbers[key+'Months']=row['design_months']
    if len(numbers)!=12:
        raise ValueError('Missing conditional or size-controlled probability targets')
    return ''.join('\\newcommand{\\'+k+'}{'+f'{v:.2f}'+'}\n' for k,v in numbers.items())


def prefix_table(folder):
    lines=[r"\begin{table}[htbp]\centering",
           r"\caption{Conditional five-standard-deviation discovery exposures using the audited quark continuum subsample. The sample includes five rare prompt four-lepton processes. The electroweak four-lepton plus two-jet calculation is in progress. The local test specifies 125~GeV. The global test scans both declared mass ranges with a common Higgs mass.}\label{tab:historical-reach}",
           r"\begin{tabular}{@{}lrrrrrr@{}}\toprule",
           r"& \multicolumn{2}{c}{Local [fb$^{-1}$]} & \multicolumn{2}{c}{Global [fb$^{-1}$]} & \multicolumn{2}{c}{Design months} \\",
           r"Channel & 50\% & 90\% & 50\% & 90\% & 50\% & 90\% \\ \midrule"]
    for channel,label in [('diphoton',r'$\gamma\gamma$'),('fourlepton',r'$4\ell$'),('combined','Combined')]:
        suffix='' if channel=='fourlepton' else '-sideband-scan'
        record=json.loads((folder/f'simulated_prefix-{channel}{suffix}.json').read_text())
        crossings=sorted(record['crossings'],key=lambda r:r['power_requested'])
        cells=[r[k] for k in ['local_fb_inv','global_luminosity_fb_inv','global_design_months'] for r in crossings]
        lines.append(label+' & '+' & '.join(f'{x:.2f}' for x in cells)+r' \\')
    return '\n'.join(lines+[r'\bottomrule\end{tabular}',r'\end{table}',''])


def calendar_table(path):
    rows=list(csv.DictReader(path.open()))
    if len(rows)!=4:
        raise ValueError('Expected two probabilities for each of the two schedules')
    def fmt(s):
        d=date.fromisoformat(s)
        return f'{d.day} {d:%b %Y}'
    labels={'ssc_plan':'Slower SSC start','lhc_like':'Scaled CMS profile'}
    body=''.join(f"{labels[r['schedule']]} & {float(r['discovery_probability']):.0%}".replace('%',r'\%')+
        f" ({float(r['exposure_fb_inverse']):.2f}~fb"+r"$^{-1}$) & "+
        fmt(r['data_available'])+' & '+fmt(r['announcement_opportunity'])+r' \\'+'\n' for r in rows)

    return (r'\begin{tabular}{@{}llrr@{}}\toprule'+'\n'+
        r'Luminosity history & Discovery probability & Exposure available & Public seminar \\ \midrule'+'\n'+
        body+r'\botrule\end{tabular}'+'\n')


def seminar_macros(path):
    doc=json.loads(path.read_text())
    lines=[]
    for series in doc['results']:
        if series['instrumental']=='zero':
            continue
        for name,threshold in [('Median',.5),('Ninety',.9)]:
            public=next((r for r in series['opportunities'] if r['probability_discovery_by_seminar']>=threshold),None)
            value=date.fromisoformat(public['seminar']).strftime('%B %Y') if public else 'outside the example calendar'
            label={'lhc_like':'LHC','ssc_plan':'SSC'}[series['schedule']]
            lines.append("\\newcommand{\\Occ"+label+name+'}{'+value+'}')
    if len(lines)!=4:
        raise ValueError('Missing a seminar history or probability')
    return '\n'.join(lines)+'\n'


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('inputs',type=Path,help='Historical analysis output or the released historical directory')
    p.add_argument('paper',type=Path,help='Checkout of the HiggsAtSSC manuscript')
    p.add_argument('--install',action='store_true',help='Update the named manuscript inputs')
    p.add_argument('--prefix-200k',action='store_true',help='Use the explicitly labelled finite-sample study')
    a=p.parse_args()
    if not (a.paper/'main.tex').is_file():
        p.error('Specify a manuscript checkout containing main.tex')
    base=a.inputs
    data=base/'reach'
    scenario='simulated'
    if a.prefix_200k:
        data=data/'prefix-200k'
        scenario='simulated_prefix'
    search=json.loads((data/f'{scenario}-combined-sideband-scan.json').read_text())
    joint_path='simultaneous.json' if a.prefix_200k else 'simultaneous-backgrounds.json'
    joint=json.loads((data/joint_path).read_text())
    if search['scenario']!=scenario or joint['scenario']!=scenario:
        raise ValueError('Mixed study or detector convention')
    figure_sources={k:base/(v+'.pdf') for k,v in FIGURES.items()}
    lepton='prefix-' if a.prefix_200k else 'fourlepton-'
    for name,suffix in [('lepton-observables','observables'),('lepton-mass','mass')]:
        figure_sources['historical-'+name]=base/'fourlepton'/(lepton+suffix+'.pdf')
    power=data if a.prefix_200k else data/'simulated-figures'
    calendars=data if a.prefix_200k else base
    figure_sources.update({'historical-discovery':power/'sideband-discovery-probability.pdf',
        'historical-uncertainty':power/'uncertainty-power.pdf',
        'historical-calendar':calendars/'historical-calendar.pdf',
        'historical-scheduled-announcements':calendars/'scheduled-announcements.pdf'})
    expected={Path('figures')/(name+'.pdf'):source.read_bytes() for name,source in figure_sources.items()}
    scope=("The current benchmark uses 200,000 quark-continuum showers per flavour and five rare prompt four-lepton samples. The pure electroweak four-lepton plus two-jet samples are still being integrated." if a.prefix_200k else
           "The simulation includes the quark and gluon continua, rare prompt processes and non-Higgs electroweak production of four leptons and two jets.")
    expected[Path('sections/historical-numbers.tex')]=(macros(search,joint)+seminar_macros(data/'scheduled-looks.json')+
        "\\newcommand{\\HistScope}{"+scope+"}\n").encode()
    expected[Path('sections/historical-calendar-rows.tex')]=calendar_table(calendars/'historical-calendar.csv').encode()
    if a.prefix_200k:
        expected[Path('sections/historical-reach-table.tex')]=prefix_table(data).encode()
    else:
        expected[Path('sections/historical-reach-table.tex')]=(base/'historical-reach-table.tex').read_bytes()
    for filename,data in expected.items():
        path=a.paper/filename
        if a.install:
            path.write_bytes(data)
        elif not path.is_file() or path.read_bytes()!=data:
            raise ValueError(f'Manuscript input differs: {filename}')
    print(f'{"Installed" if a.install else "Verified"} {len(expected)} manuscript tables, figures and numerical inputs for {scenario}.')


if __name__=='__main__':
    main()
