"""Prepare or audit the manuscript figures and numerical statements from a historical replay."""
import argparse
import csv
from datetime import date
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
FIGURES={
    "historical-gem-diphoton":"gem/diphoton-mass",
    "historical-fourlepton":"fourlepton/benchmark",
    "historical-lhc-fakes":"lhc/jet-fakes",
    "historical-photon-mass-response":"diphoton/mass-response",
    "historical-photon-observables":"diphoton/diphoton-observables",
    "historical-photon-angle":"diphoton/angular-selected",
    "historical-modern-diphoton":"diphoton/diphoton-mass",
    "historical-sidebands":"diphoton/sideband-validation",
}


def macros(results, joint, ew=None):
    numbers={}
    for prob,row in zip(('Median','Ninety'), sorted(results['crossings'],key=lambda r:r['power_requested'])):
        numbers['Hist'+prob]=row['global_luminosity_fb_inv']
        numbers['Hist'+prob+'Months']=row['global_design_months']
    models=joint['results'] if ew is None else ew['protected_including_photon_HF_EW_and_instrumental']
    if ew is not None and not {'rate_zero','rate_x4'}.issubset(ew['ew_spectra']):
        raise ValueError('The prompt uncertainty must include the full electroweak normalization variation')
    for model in models:
        group='HF' if model['instrumental']=='zero' else 'Instrumental'
        for row in model['conditional_sufficient' if ew is None else 'tests']:
            if row['mass_hypotheses']==161:
                key=group+('Median' if row['target_power']==.5 else 'Ninety')
                numbers[key]=row['luminosity_fb_inv']
                numbers[key+'Months']=row['design_months']
    if len(numbers)!=12:
        raise ValueError('Missing conditional or size-controlled probability targets')
    anchor=next(row for row in results['crossings'] if row['power_requested']==.5)
    numbers['GlobalPCheck']=1e7*anchor['checked_global_p']
    numbers['GlobalPError']=1e7*anchor['checked_global_p_mc_se']
    numbers['GlobalPowerCheck']=100*anchor['checked_power']
    numbers['GlobalPowerError']=100*anchor['checked_power_mc_se']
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


def assumptions_table(folder, central):
    definitions = [
        ('gem_legacy_photon_rate', r'GEM diphoton signal and continuum rates'),
        ('gem', r'Updated signal, GEM diphoton continuum'),
        (central, r'Updated signal and simulated backgrounds'),
        ('simulated_ggf_only', r'Gluon fusion alone in both channels'),
        ('simulated_native_ggf', r'Native MiNNLO gluon-fusion normalization'),
        ('simulated_born_mixture', r'Jet-to-photon probabilities by jet flavour'),
        ('simulated_cone', r'Cone-isolated prompt diphoton calculation'),
        ('simulated_fake_stress', r'Doubled $\gamma j$ and quadrupled $jj$'),
        ('simulated_mixed_zz', r'Mixed-flavour neutral continuum raised by 63\%'),
        ('simulated_sdc_background', r'Four-lepton continuum stress from SDC'),
    ]
    lines = [r'\begin{tabular}{@{}lrr@{}}\toprule',
             r'Assumption & 50\% [fb$^{-1}$] & 90\% [fb$^{-1}$] \\ \midrule']
    for i, (name, label) in enumerate(definitions):
        record = json.loads((folder / f'{name}-combined-sideband-scan.json').read_text())
        if (record['scenario'], record['channel'], record['treatment']) != (name, 'combined', 'photon_on_off_scan'):
            raise ValueError(f'Unexpected analysis for {name}')
        exposures = {row['power_requested']: row['global_luminosity_fb_inv'] for row in record['crossings']}
        if set(exposures) != {.5, .9}:
            raise ValueError(f'Missing discovery probability for {name}')
        if i == 3:
            lines.append(r'\midrule')
        lines.append(f'{label} & {exposures[.5]:.2f} & {exposures[.9]:.2f} '+r'\\')
    return '\n'.join([*lines, r'\botrule\end{tabular}', ''])


def lepton_yields(archive_path, rare_path):
    archive=json.loads(archive_path.read_text())
    rare=json.loads(rare_path.read_text())
    edges=archive['mass_edges_gev']
    flavours=archive['flavours']
    if (rare['mass_edges_gev'],rare['flavours'])!=(edges,flavours):
        raise ValueError('Different mass bins or flavour definitions for rare and continuum samples')
    n=len(edges)-1
    selected={f:{i*n+b for b in range(n) if 120<=edges[b] and edges[b+1]<=130}
              for i,f in enumerate(flavours)}
    selected['All']=set.union(*selected.values())
    categories={'Higgs':[],r'$q\bar q\to4\ell$':[],r'$gg\to4\ell$':[],
                'Rare prompt':[]}
    for row in archive['samples']:
        key='Higgs' if row['category']=='signal' else { 'qq':r'$q\bar q\to4\ell$','gg':r'$gg\to4\ell$'}[row['sample'].split('_')[1]]
        categories[key].append(row)
    for row in rare['prompt_samples']:
        key=r'EW $4\ell jj$' if row['generation']['name'].startswith('ew4ljj_') else 'Rare prompt'
        categories.setdefault(key,[]).append(row)
    lines=[r'\begin{tabular}{@{}lrrrr@{}}\toprule',r'Process & $4e$ & $2e2\mu$ & $4\mu$ & All \\ \midrule']
    for key,rows in categories.items():
        values=[]
        for f in ('4e','2e2mu','4mu','All'):
            use=selected[f]
            mean=sum(v for row in rows for i,v in row['rates_fb'] if i in use)
            var=sum(v*(1 if i==j else 2) for row in rows for i,j,v in row['source_covariance_fb2'] if i in use and j in use)
            if key==r'EW $4\ell jj$':
                # Flavours from the same hard integral move together.
                for nuisance in rare.get('shared_normalizations', []):
                    shift=sum(v for derivative in nuisance['derivatives_fb'].values()
                              for i,v in derivative if i in use)
                    var+=shift**2
            if var < -1e-12: raise ValueError('Negative variance in flavour table')
            events,error=10*mean,10*math.sqrt(max(0,var))
            if events==error==0:
                values.append(r'\textemdash')
            elif 0<abs(events)<.001:
                order=math.floor(math.log10(abs(events)))
                values.append(f'$({events/10**order:.1f}\\pm{error/10**order:.1f})10^{{{order}}}$')
            else:
                decimals=3 if abs(events)<.1 else 2
                if error>0:
                    decimals=max(decimals,-math.floor(math.log10(error)))
                values.append(f'${events:.{decimals}f}\\pm{error:.{decimals}f}$')
        lines.append(key+' & '+' & '.join(values)+r' \\')
    return '\n'.join([*lines,r'\botrule\end{tabular}',''])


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


def tracker_macros(path):
    doc=json.loads(path.read_text())
    keys={'tracker_and_sdc_muons':'TrackerVeto','tracker_without_veto_and_sdc_muons':'TrackerLoose'}
    out={}
    for row in doc['rows']:
        name=keys.get(row['working_point'])
        if name:
            base=name if row['shared_fraction']==0 else 'TrackerPhoton'
            key=base+('Median' if row['power']==.5 else 'Ninety')
            value=row['preferred_sufficient_fb_inv']
            if key in out and abs(out[key]-value)>1e-7:
                raise ValueError('Inconsistent lepton-independent photon limit')
            out[key]=value
    if len(out)!=6:
        raise ValueError('Incomplete tracker study')
    return ''.join('\\newcommand{\\'+key+'}{'+f'{v:.2f}'+'}\n' for key,v in sorted(out.items()))


def common_threshold_macros(folder,scenario):
    weighted=scenario=='simulated_ew_weighted'
    filename='ew-photon-common-threshold.json' if weighted else scenario+'-combined-coherent-shapes.json'
    record=json.loads((folder/filename).read_text())
    if record['scenario']!=scenario:
        raise ValueError('Common-threshold check uses a different simulation')
    if weighted:
        family=set(record['ew_spectra'])
        if len(family)!=11 or not {'rate_zero','rate_x4'}.issubset(family) or len(set(record['photon_spectra']))!=21:
            raise ValueError('Incomplete photon and electroweak hypothesis families')
    rows={r['target']:r for r in record['robust_crossings']}
    out={}
    for label,prob in [('Median',.5),('Ninety',.9)]:
        row=rows[prob]
        out['Shape'+label]=row['global_fb_inv']
        out['Shape'+label+'Months']=row['design_months']
    return ''.join('\\newcommand{\\'+key+'}{'+f'{v:.2f}'+'}\n' for key,v in out.items())


def direct_inputs(folder, reference):
    """Manuscript products from the independently generated EW background and its combined fit."""
    from calendar_plot import plot as plot_calendar
    from plots import direct_lepton_figures

    fit = folder / "combined-sideband-scan.json"
    result = json.loads(fit.read_text())
    family = json.loads((folder / "common-threshold.json").read_text())
    if (result["scenario"], result["channel"], result["treatment"]) != (
        "simulated_direct_ew", "combined", "photon_on_off_scan"
    ) or family["direct_scan_input_sha256"] != result["scan_input_sha256"]:
        raise ValueError("The direct exposures and common-threshold check must use the same combined scan")
    protected = family["supported_exposure_check"]
    if not protected["all_envelope_nulls_below_target"] or protected["native_power"]["probability"] < .9:
        raise ValueError("The reported exposure must demonstrate 90% power with the protected threshold")

    products = {}
    lines = [
        r"\begin{table}[htbp]\centering",
        r"\caption{Luminosity for one SSC experiment to discover a 125~GeV Higgs in the combined diphoton and four-lepton search. We vary the simulation of the electroweak $4\ell jj$ background and use the same signal, photon sidebands and other four-lepton backgrounds. The percentages are the probabilities of crossing the one-sided $5\sigma$ threshold.}\label{tab:direct-ew-reach}",
        r"\setlength{\tabcolsep}{4pt}",
        r"\begin{tabular}{@{}lrrrrrr@{}}\toprule",
        r"& \multicolumn{2}{c}{Local [fb$^{-1}$]} & \multicolumn{2}{c}{Global [fb$^{-1}$]} & \multicolumn{2}{c}{Global [months]} \\",
        r"EW $4\ell jj$ sample & 50\% & 90\% & 50\% & 90\% & 50\% & 90\% \\ \midrule",
    ]
    for label, scan in (("Importance sampled", reference), ("Direct generation", result)):
        rows = sorted(scan["crossings"], key=lambda r: r["power_requested"])
        if [row["power_requested"] for row in rows] != [.5, .9]:
            raise ValueError("The comparison needs both discovery probabilities")
        cells = [f"{row[key]:.{digits}f}" for key, digits in (
            ("local_fb_inv", 3), ("global_luminosity_fb_inv", 3), ("global_design_months", 2)
        ) for row in rows]
        lines.append(" & ".join([label, *cells]) + r" \\")
    products[Path("sections/direct-ew-reach.tex")] = "\n".join([
        *lines, r"\bottomrule\end{tabular}", r"\end{table}", ""
    ]).encode()
    numbers = {"DirectProtectedNinety": protected["global_fb_inv"]}
    for row in result["crossings"]:
        key = "DirectMedian" if row["power_requested"] == .5 else "DirectNinety"
        numbers[key] = row["global_luminosity_fb_inv"]
        numbers[key + "Months"] = row["global_design_months"]
    products[Path("sections/direct-ew-numbers.tex")] = "".join(
        rf"\newcommand{{\{key}}}{{{value:.{3 if key in ('DirectMedian', 'DirectNinety') else 2}f}}}" + "\n"
        for key, value in numbers.items()
    ).encode()

    controls = HERE / "fourlepton_controls/direct-20261208/spectra.json"
    products[Path("sections/direct-ew-flavour-yields.tex")] = lepton_yields(
        HERE / "fourlepton/archive-spectra.json", controls
    ).encode()
    with TemporaryDirectory() as tmp:
        out = Path(tmp)
        direct_lepton_figures(out)
        for name in ("direct-ew-lepton-mass.pdf", "direct-ew-lepton-observables.pdf"):
            products[Path("figures") / name] = (out / name).read_bytes()
        plot_calendar(fit, HERE / "reach/ssc-mock-luminosity.csv", out)
        products[Path("figures/direct-ew-calendar.pdf")] = (out / "historical-calendar.pdf").read_bytes()
        products[Path("sections/direct-ew-calendar-rows.tex")] = calendar_table(out / "historical-calendar.csv").encode()
    return products


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('inputs',type=Path,help='Historical analysis output or the released historical directory')
    p.add_argument('paper',type=Path,help='Checkout of the HiggsAtSSC manuscript')
    p.add_argument('--install',action='store_true',help='Update the named manuscript inputs')
    p.add_argument('--direct-ew-fit',type=Path,help='Add the direct EW comparison from a direct_ew.py output directory')
    scope_group=p.add_mutually_exclusive_group()
    scope_group.add_argument('--prefix-200k',action='store_true',help='Use the explicitly labelled quark subsample')
    scope_group.add_argument('--full-quarks',action='store_true',help='Use the complete quark sample and five rare prompt processes')
    scope_group.add_argument('--weighted-ew',action='store_true',help='Use complete quark spectra and all eight rare prompt processes from the weighted electroweak calculation')
    a=p.parse_args()
    if a.direct_ew_fit:
        if a.prefix_200k or a.full_quarks:
            p.error('The direct comparison uses the eight-prompt importance-sampled reference')
        a.weighted_ew=True
    if not (a.paper/'main.tex').is_file():
        p.error('Specify a manuscript checkout containing main.tex')
    base=a.inputs
    data=base/'reach'
    scenario='simulated'
    if a.prefix_200k:
        data=data/'prefix-200k'
        scenario='simulated_prefix'
    elif a.full_quarks:
        data=data/'full-qq-five-prompt'
        scenario='simulated_full_qq'
    elif a.weighted_ew:
        data=data/'full-qq-weighted-ew'
        scenario='simulated_ew_weighted'
    five_prompt=a.prefix_200k or a.full_quarks
    named=five_prompt or a.weighted_ew
    search=json.loads((data/f'{scenario}-combined-sideband-scan.json').read_text())
    joint_path='simultaneous.json' if named else 'simultaneous-backgrounds.json'
    joint=json.loads((data/joint_path).read_text())
    if search['scenario']!=scenario or joint['scenario']!=scenario:
        raise ValueError('Mixed study or detector convention')
    figure_sources={k:base/(v+'.pdf') for k,v in FIGURES.items()}
    lepton={ 'simulated_prefix':'prefix-','simulated_full_qq':'full-five-',
            'simulated_ew_weighted':'weighted-ew-','simulated':'fourlepton-'}[scenario]
    for name,suffix in [('lepton-observables','observables'),('lepton-mass','mass')]:
        figure_sources['historical-'+name]=base/'fourlepton'/(lepton+suffix+'.pdf')
    power=data if named else data/'simulated-figures'
    calendars=data if named else base
    figure_sources.update({'historical-discovery':power/'sideband-discovery-probability.pdf',
        'historical-uncertainty':power/'uncertainty-power.pdf',
        'historical-calendar':calendars/'historical-calendar.pdf',
        'historical-scheduled-announcements':calendars/'scheduled-announcements.pdf'})
    expected={Path('figures')/(name+'.pdf'):source.read_bytes() for name,source in figure_sources.items()}
    scope=("The current benchmark uses 200,000 quark-continuum showers per flavour and five rare prompt four-lepton samples. The pure electroweak four-lepton plus two-jet samples are still being integrated." if a.prefix_200k else
           "The current benchmark uses the complete quark and gluon continua and five rare prompt four-lepton samples. The pure electroweak four-lepton plus two-jet contribution is evaluated separately." if a.full_quarks else
           "The simulation includes the quark and gluon continua, five rare prompt processes and the three flavours of non-Higgs electroweak four-lepton plus two-jet production, evaluated with weighted full tree amplitudes." if a.weighted_ew else
           "The simulation includes the quark and gluon continua, rare prompt processes and non-Higgs electroweak production of four leptons and two jets.")
    ew=json.loads((data/'ew-null-intervals.json').read_text()) if a.weighted_ew else None
    seminars=data/('scheduled-looks-ew.json' if a.weighted_ew else 'scheduled-looks.json')
    expected[Path('sections/historical-numbers.tex')]=(macros(search,joint,ew)+seminar_macros(seminars)+
        tracker_macros(data/'tracker-power.json')+common_threshold_macros(data,scenario)+
        "\\newcommand{\\HistScope}{"+scope+"}\n").encode()
    expected[Path('sections/historical-calendar-rows.tex')]=calendar_table(calendars/'historical-calendar.csv').encode()
    expected[Path('sections/historical-assumptions.tex')]=assumptions_table(data,scenario).encode()
    archive='archive-prefix200k.json' if a.prefix_200k else 'archive-spectra.json'
    rare=base/'reach/prefix-200k/prompt.json' if five_prompt else base/'fourlepton_controls'/('spectra-importance.json' if a.weighted_ew else 'spectra.json')
    expected[Path('sections/historical-flavour-yields.tex')]=lepton_yields(base/'fourlepton'/archive,rare).encode()
    if a.prefix_200k:
        expected[Path('sections/historical-reach-table.tex')]=prefix_table(data).encode()
    elif a.full_quarks or a.weighted_ew:
        table=(data/'historical-reach-table.tex').read_text()
        scope_label='tab:historical-reach-'+scenario.replace('_','-')
        if scope_label not in table:
            raise ValueError('Wrong study in independently generated luminosity table')
        expected[Path('sections/historical-reach-table.tex')]=table.replace(scope_label,'tab:historical-reach').encode()
    else:
        expected[Path('sections/historical-reach-table.tex')]=(base/'historical-reach-table.tex').read_bytes()
    if a.direct_ew_fit:
        expected.update(direct_inputs(a.direct_ew_fit, search))
    for filename,data in expected.items():
        path=a.paper/filename
        if a.install:
            path.write_bytes(data)
        elif not path.is_file() or path.read_bytes()!=data:
            raise ValueError(f'Manuscript input differs: {filename}')
    studies = f'{scenario} and the independent electroweak refit' if a.direct_ew_fit else scenario
    print(f'{"Installed" if a.install else "Verified"} {len(expected)} manuscript tables, figures and numerical inputs for {studies}.')


if __name__=='__main__':
    main()
