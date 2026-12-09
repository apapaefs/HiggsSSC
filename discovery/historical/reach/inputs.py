"""Assemble conditional GEM-style mass-window hypotheses for one SSC experiment."""
import csv
import gzip
import hashlib
import json
import os
import tempfile
from pathlib import Path

import numpy as np

HERE=Path(__file__).resolve().parent
HIST=HERE.parent
MASSES=np.arange(80.,160.01,.5)
MODES=("gg_h","vbf_h","wp_h","wm_h","z_h","gg_z_h","tt_h")
PROMPT4L=('ttz','wwz','wzz','zzz','zzz_invisible','ew4ljj_4e','ew4ljj_mixed','ew4ljj_4mu')
DIRECT_EW="simulated_direct_ew"
DIRECT_EW_DIAGNOSTIC="simulated_direct_ew_diagnostic"
DIRECT_EW_PILOT_NORM="simulated_direct_ew_pilot_normalization"
DIRECT_EW_PEAK=(DIRECT_EW+"_peak_down",DIRECT_EW+"_peak_up")
DIRECT_EW_ACCEPTED_CHART=(DIRECT_EW+"_accepted_chart_down",DIRECT_EW+"_accepted_chart_up")
DIRECT_EW_SCOPES=(DIRECT_EW,DIRECT_EW_PILOT_NORM,*DIRECT_EW_PEAK,*DIRECT_EW_ACCEPTED_CHART)
SCENARIOS=("gem","gem_fake_stress","gem_signal_response","gem_direct_response","gem_4e_response",
           "gem_pointing","gem_vertex","gem_legacy_photon_rate","simulated","simulated_fake_stress","simulated_born_mixture","simulated_native_ggf","simulated_ggf_only","simulated_cone","simulated_bbh","simulated_sdc_background","simulated_electron_fakes","simulated_correlated_fakes","simulated_continuum4l","simulated_theory_low","simulated_theory_high","simulated_lhc_response","simulated_lhc_penalty","simulated_mixed_zz","simulated_prefix","simulated_full_qq","simulated_ew_weighted","simulated_ew_peak_up","simulated_ew_peak_down","simulated_ew_tail_up","simulated_ew_tail_down","simulated_ew_jet15","simulated_ew_jet20","simulated_ew_leading_zero","simulated_ew_leading_x4","simulated_ew_rate_zero","simulated_ew_rate_x4","simulated_modern_templates")
SCENARIOS += DIRECT_EW_SCOPES
if os.environ.get("SSC_DIRECT_EW_DIAGNOSTIC"):
    SCENARIOS += (DIRECT_EW_DIAGNOSTIC,)


def table(path):
    return np.genfromtxt(path,delimiter=",",names=True,encoding="utf-8",dtype=None)


def read_json(path):
    return json.loads(path.read_text())


def write_result(path,record):
    with tempfile.NamedTemporaryFile('w',dir=path.parent,prefix='.'+path.name+'.',delete=False) as stream:
        json.dump(record,stream,indent=2,allow_nan=False)
        stream.write('\n')
    os.chmod(stream.name,0o644)
    os.replace(stream.name,path)


def signal_scale(mode,scenario):
    if scenario=="simulated_ggf_only":
        return float(mode=="gg_h")
    if scenario in ("simulated_theory_low","simulated_theory_high") and mode=="gg_h":
        d=read_json(HERE/"shared-ggf.json");u=d["uncertainty"]
        move=(u["scale_up_pb"]+u["pdf_stddev_pb"] if scenario.endswith("high") else
              -u["scale_down_pb"]-u["pdf_stddev_pb"])
        return 1+move/d["central_pb"]
    if scenario=="simulated_native_ggf" and mode=="gg_h":
        native=read_json(HIST.parent/"published/results.json")["signal_normalization_check"]["native_hjminnlo_pb"]
        nominal=read_json(HIST.parent/"gem_signal/inputs/mode_rates.json")["modes"]["gg_h"]["cross_section_pb"]
        return native/nominal
    return 1.


def physical(values,edges,sparse_signal=False):
    """Project signed estimates to nonnegative rates while preserving broad region sums."""
    values=np.array(values,float)
    before=float(-np.minimum(values,0).sum())
    masks=[(edges[:-1]>=a)&(edges[1:]<=b) for a,b in
           zip([edges[0],120.,130.],[120.,130.,edges[-1]])]
    if sparse_signal and any(values[mask].sum()<0 for mask in (masks[0],masks[2])):
        # A signed-weight ggF reference has -0.000004 fb in its 4mu high
        # tail. Pool only the two tails to preserve the peak and total rate.
        masks=[masks[1],masks[0]|masks[2]]
    for use in masks:
        total=values[use].sum()
        pos=np.maximum(values[use],0.)
        if total<0: raise ValueError("Negative integrated rate in mass region")
        values[use]=pos*total/pos.sum() if pos.sum()>0 else 0.
    return values,before


def windows(edges,widths,masses):
    # Cell edges nearest the stated +/-2 sigma limits; original 4l archive has 0.5 GeV cells.
    limits=np.column_stack((masses-2*widths,masses+2*widths))
    return np.abs(edges[None,None,:]-limits[:,:,None]).argmin(axis=2).T


def component(name,signal,background,edges,widths,masses):
    s,cs=physical(signal,edges,sparse_signal=True)
    b,cb=physical(background,edges)
    left,right=windows(edges,widths,masses)
    return dict(name=name,s=s,b=b,edges=edges,lo=left,hi=right,clipped_fb=[cs,cb])


def mass_strength(masses,centre_edges,templates,comp):
    """Translate each generated line shape to the tested mass, then interpolate yields."""
    anchors=np.array(sorted(templates))
    offsets=comp["edges"][np.column_stack([comp["lo"],comp["hi"]])]-masses[:,None]
    values=[]
    for mass in anchors:
        edges=centre_edges(mass)
        cumulative=np.r_[0.,np.cumsum(templates[mass])]
        pair=np.interp(offsets,edges,cumulative)
        values.append(pair[:,1]-pair[:,0])
    strength=np.array([np.interp(m,anchors,np.array(values)[:,i]) for i,m in enumerate(masses)])
    return strength/strength[np.flatnonzero(masses==125.)[0]]


def photon(scenario,masses):
    data=table(HIST/"diphoton/signal-spectra.csv")
    data=data[data["selection"]=="gem_approximation"]
    edges=np.arange(70.,170.01,.25)
    centers=(edges[:-1]+edges[1:])/2
    full=np.r_[data["low_gev"],data["high_gev"][-1]]
    sig=sum(data[k]*signal_scale(k,scenario) for k in MODES)
    if scenario in ("simulated_lhc_response","simulated_lhc_penalty"):
        sig*=read_json(HERE/"lhc-response.json")["diphoton"]["relative_signal_for_equal_z"]
    if scenario=="simulated_bbh":
        bbh=read_json(HIST/"diphoton/bbh/acceptance.json")
        np.testing.assert_array_equal(bbh["mass_edges_gev"],full)
        scaled=bbh["ggf_reference_efficiency"]/bbh["results"]["ggH"]["cutflow"]["trigger"]["efficiency"]
        sig+=1000*bbh["production_pb"]*bbh["branching_fraction"]*scaled*np.array(bbh["results"]["bbH"]["selected_probability_by_mass"])
    # No invented resolution within a 1 GeV input bin. The quarter GeV cells
    # represent a piecewise constant event density throughout that bin.
    sig=np.diff(np.interp(edges,full,np.r_[0.,np.cumsum(sig)]))
    ref=table(HIST/"gem/reference.csv")
    nodes=ref["mass_gev"]
    base=np.interp(centers,nodes,[1010,520,480,250,140,110,82])
    if scenario=="gem_legacy_photon_rate":
        # GEM tabulated its post-angle signal before the conditional trigger.
        # The 125 GeV interpolation precedes the counting window.
        sig*=.988*np.interp(125.,nodes,ref["angular_signal_fb"])/sig.sum()
    elif scenario=="gem_fake_stress":
        extra=ref["photon_quark_fb_per_gev"]+ref["photon_gluon_fb_per_gev"]+3*ref["dijet_fb_per_gev"]
        base+=np.interp(centers,nodes,extra)
    elif scenario in ("gem_signal_response","gem_direct_response"):
        comparison=table(HIST/"gem/comparison.csv")
        if scenario=="gem_signal_response":
            rows=comparison[comparison["observable"]=="signal_angular"]
            # Anchor the true 125 GeV signal at the interpolated ratio of
            # historical to independently simulated acceptance; do not alter its shape.
            sig*=np.interp(125.,rows["mass_gev"],1/rows["ratio"])
        else:
            rows=comparison[comparison["observable"]=="direct_angular_pTmin12"]
            correction=np.interp(centers,rows["mass_gev"],rows["ratio"])
            base+=(correction-1)*np.interp(centers,nodes,ref["direct_angular_fb_per_gev"])
    elif scenario not in SCENARIOS and scenario!=DIRECT_EW_DIAGNOSTIC:
        raise ValueError(f"Unknown photon background scenario {scenario}")
    rare=table(HIST/"diphoton/rare-spectra.csv")
    if not np.array_equal(rare["low_gev"],full[:-1]): raise ValueError("Rare spectra have different binning")
    rarerate=sum(rare[k] for k in rare.dtype.names[2:])
    bg=base*np.diff(edges)+np.diff(np.interp(edges,full,np.r_[0.,np.cumsum(rarerate)]))
    if scenario.startswith("simulated"):
        key={"simulated_fake_stress":"gem_fake_stress_rate","simulated_born_mixture":"born_mixture_rate","simulated_cone":"fixed_cone_prompt_rate"}.get(scenario,"nominal_rate")
        with np.load(HIST/"diphoton/background-variations.npz") as archive:
            np.testing.assert_array_equal(archive["edges"],full)
            # All five rare backgrounds are already in these complete spectra.
            bg=np.diff(np.interp(edges,full,np.r_[0.,np.cumsum(archive[key])]))
    response=table(HIST/"gem/mass-response.csv")
    widths=np.interp(masses,response["mass_gev"],response["core_width_gev"])
    if scenario=='gem_pointing':
        from scipy.special import ndtr
        with gzip.open(HIST/'gem/signal-runs.json.gz','rt') as stream:runs=json.load(stream)['runs']
        anchors=response['mass_gev']
        varied=[np.mean([r['pointing_width_gev'] for r in runs if r['mass_gev']==m]) for m in anchors]
        widths=np.interp(masses,anchors,varied)
        sigma=np.sqrt(np.interp(125.,anchors,varied)**2-np.interp(125.,anchors,response['core_width_gev'])**2)
        step=edges[1]-edges[0];k=int(np.ceil(8*sigma/step))
        kernel=np.diff(ndtr((np.arange(-k,k+2)-.5)*step/sigma))
        sig=np.convolve(sig,kernel,mode='same')
    elif scenario=='gem_vertex':
        # Bound the loss if every wrong-vertex event misses the peak and
        # no events with gross mass misassignment contribute to the scan.
        sig*=.95
    with gzip.open(HIST/"gem/signal-runs.json.gz","rt") as stream:runs=json.load(stream)["runs"]
    if scenario=="simulated_modern_templates":
        card=read_json(HIST/"diphoton/mass-templates.json")
        templates=card["templates"]; offsets=np.asarray(card["offset_edges_gev"])
        widths=np.interp(masses,[r["mass_gev"] for r in templates],[r["core_width_gev"] for r in templates])
        # Independent modern ggF sample replaces only the dominant ggF line
        # at 125 GeV. Its response includes acceptance and resolution.
        t=next(r for r in templates if r["mass_gev"]==125)
        rates=read_json(HIST/"diphoton/mode-rates.json")["gg_h"]
        g125=1000*rates["production_pb"]*rates["branching_fraction"]
        old=np.diff(np.interp(edges,full,np.r_[0.,np.cumsum(data["gg_h"])]))
        new=np.diff(np.interp(edges-125.,offsets,np.r_[0.,np.cumsum(t["offset_probability_per_decay"])]))
        sig=sig-old+g125*new
        # The vintage inclusive rate supplies only its relative mass dependence.
        # Multiplying the new efficiency-weighted line shape applies acceptance once.
        vm=sorted({r["mass_gev"] for r in runs})
        incl=[np.mean([r["rates_fb"]["inclusive"] for r in runs if r["mass_gev"]==mass]) for mass in vm]
        gen={r["mass_gev"]:np.interp(r["mass_gev"],vm,incl)*np.asarray(r["offset_probability_per_decay"])
             for r in templates}
        gamma=component("diphoton",sig,bg,edges,widths,masses)
        return gamma,mass_strength(masses,lambda _:offsets,gen,gamma)
    gamma=component("diphoton",sig,bg,edges,widths,masses)
    hist="pointing_hist" if scenario=="gem_pointing" else "energy_hist"
    generated={m:np.mean([r[hist]["bins_fb"] for r in runs if r["mass_gev"]==m],axis=0)
               for m in sorted({r["mass_gev"] for r in runs})}
    return gamma,mass_strength(masses,lambda m:np.linspace(-10.,10.,81),generated,gamma)


def audited_prefix(scenario):
    return scenario=="simulated_prefix" or os.environ.get("SSC_AUDITED_PREFIX")=="1"


def five_prompt(scenario):
    return audited_prefix(scenario) or scenario=='simulated_full_qq' or os.environ.get('SSC_FIVE_PROMPT')=='1'


def weighted_ew(scenario):
    return scenario.startswith('simulated_ew_') or os.environ.get('SSC_WEIGHTED_EW')=='1'


def lepton_release(scenario):
    if scenario in DIRECT_EW_SCOPES:return 'full quark archive and eight rare prompt sources, three independent native electroweak samples'
    if scenario==DIRECT_EW_DIAGNOSTIC:return 'short-cohort diagnostic with independent native electroweak samples'
    if weighted_ew(scenario):return 'full quark archive and eight rare prompt sources, three full-matrix-element importance samples'
    if audited_prefix(scenario):return '200k quark prefix and five non-EW rare prompt sources'
    if five_prompt(scenario):return 'full quark archive and five non-EW rare prompt sources'
    return 'full source release'


def fourlepton_files(scenario):
    if scenario==DIRECT_EW_DIAGNOSTIC:
        location=os.environ.get('SSC_DIRECT_EW_DIAGNOSTIC')
        if not location or not Path(location).is_file():
            raise ValueError("The short-cohort diagnostic requires an archived packet. Run direct_ew.py "
                             "--diagnostic-spectra PATH --output SEPARATE_DIRECTORY.")
        return HIST/'fourlepton/archive-spectra.json',Path(location)
    if scenario==DIRECT_EW_PILOT_NORM:
        return HIST/'fourlepton/archive-spectra.json', HIST/'fourlepton_controls/direct-20261208/spectra-pilot-normalization.json'
    if scenario in DIRECT_EW_SCOPES:
        return HIST/'fourlepton/archive-spectra.json', HIST/'fourlepton_controls/direct-20261208/spectra.json'
    partial=audited_prefix(scenario)
    archive=HIST/("fourlepton/archive-prefix200k.json" if partial else "fourlepton/archive-spectra.json")
    prompt=HERE/'prefix-200k/prompt.json' if five_prompt(scenario) else HIST/'fourlepton_controls/spectra.json'
    if weighted_ew(scenario):prompt=HIST/'fourlepton_controls/spectra-importance.json'
    return Path(os.environ.get("SSC_FOURLEPTON_SPECTRA",archive)),prompt


def accepted_native_chart_shift(pack, edges, up):
    """Vary the normalization of the chart with the largest native 125 GeV integration error."""
    row=next(r for r in pack["prompt_samples"] if r["generation"]["name"]=="ew4ljj_4mu")
    folder=fourlepton_files(DIRECT_EW)[1].parent/"ew4ljj_4mu"
    roster=folder/"chart-normalizations.csv"
    candidates=folder/"fit-sources.csv.gz"
    for path,digest in ((roster,row["pilot_normalization_support"]["chart_normalizations_sha256"]),
                        (candidates,row["source_audit"]["fit_sources_sha256"])):
        if hashlib.sha256(path.read_bytes()).hexdigest()!=digest:
            raise ValueError("Mismatched native chart or accepted source file")
    chart="P1_qq_llllqq/G2244.008"
    with roster.open() as f:
        record=next(r for r in csv.DictReader(f) if r["chart"]==chart)
    frac=float(record["native_integral_se_pb"])/float(record["native_cross_section_pb"])
    factor=frac if up else -min(1.,frac)
    delta=np.zeros((len(pack["flavours"]),len(edges)-1))
    with gzip.open(candidates,"rt") as f:
        for r in csv.DictReader(f):
            if r["chart"]==chart:
                if r["seed"]!="520446":raise ValueError("Accepted chart has a different replica")
                i=int(r["channel"])-1
                j=np.searchsorted(edges,float(r["mass_gev"]),side="right")-1
                delta[i,j]+=factor*1000*float(r["weight_pb"])*float(r["response_probability"])
    return delta


def fourlepton(masses,scenario):
    default,prompt_file=fourlepton_files(scenario)
    arc=read_json(default)
    shapes=read_json(HIST/"fourlepton/gem-signal.json")
    edges=np.array(arc["mass_edges_gev"])
    nf=len(arc["flavours"]); nb=len(edges)-1
    rates={k:np.zeros((nf,nb)) for k in ("signal","irreducible")}
    for item in arc["samples"]:
        cat=item["category"]
        if cat not in rates: raise ValueError(f"Unexpected 4-lepton class {cat}")
        factor=1.
        if cat=="signal":
            mode,= [m for m in MODES if item["sample"].startswith("signal_"+m+"_")]
            factor=signal_scale(mode,scenario)
        for i,v in item["rates_fb"]: rates[cat].flat[i]+=v*factor
    if scenario.startswith('simulated') and scenario!='simulated_continuum4l':
        partial=scenario not in (*DIRECT_EW_SCOPES,DIRECT_EW_DIAGNOSTIC) and five_prompt(scenario)
        pack=read_json(prompt_file)
        np.testing.assert_array_equal(pack['mass_edges_gev'],edges)
        names=[s['generation']['name'] for s in pack['prompt_samples']]
        if scenario in DIRECT_EW_SCOPES:
            ew=[r for r in pack['prompt_samples'] if r['generation']['name'].startswith('ew4ljj_')]
            valid_scopes=(('independent_native_pilot_normalization_stress',) if scenario==DIRECT_EW_PILOT_NORM else
                          ('complete_independent_unweighted','complete_independent_stratified'))
            if (pack.get('scope') not in valid_scopes or
                    pack.get('pending_samples') or
                    any(r.get('estimator')=='full_matrix_element_importance' or
                        not r['generation'].get('source_sha256') or r['generation']['generated']<=0 for r in ew)):
                raise ValueError('Incomplete independent native electroweak release')
        elif scenario==DIRECT_EW_DIAGNOSTIC:
            if pack.get('scope')!='diagnostic_short_native_cohorts' or pack.get('pending_samples'):
                raise ValueError('Expected the independently audited short native cohorts')
        elif weighted_ew(scenario):
            ew=[r for r in pack['prompt_samples'] if r['generation']['name'].startswith('ew4ljj')]
            if (pack.get('scope')!='full_madgraph_ew_importance' or pack.get('pending_samples') or
                    len(ew)!=3 or any(r.get('estimator')!='full_matrix_element_importance' for r in ew)):
                raise ValueError('Incomplete importance-weighted electroweak release')
        expected=[name for name in PROMPT4L if not name.startswith('ew4ljj')] if partial else PROMPT4L
        if sorted(names)!=sorted(expected) or list(pack['flavours'])!=list(arc['flavours']):
            raise ValueError('Incomplete prompt four-lepton production or flavour mismatch')
        for rare in pack['prompt_samples']:
            for i,v in rare['rates_fb']:rates['irreducible'].flat[i]+=v
        if scenario in DIRECT_EW_ACCEPTED_CHART:
            rates["irreducible"]+=accepted_native_chart_shift(pack,edges,scenario.endswith("_up"))
        if scenario in ('simulated_ew_rate_zero','simulated_ew_rate_x4'):
            delta=-1. if scenario.endswith('zero') else 3.
            for rare in pack['prompt_samples']:
                if rare['generation']['name'].startswith('ew4ljj'):
                    for i,y in rare['rates_fb']:rates['irreducible'].flat[i]+=delta*y
        if scenario in ('simulated_ew_leading_zero','simulated_ew_leading_x4'):
            from ew_covariance import dominant_source
            leading,_=dominant_source(pack)
            rates['irreducible']+=(-1. if scenario.endswith('zero') else 3.)*leading.reshape(nf,nb)
        if scenario in ('simulated_ew_jet15','simulated_ew_jet20'):
            threshold='15' if scenario.endswith('15') else '20'
            rows=pack['hard_jet_pt_spectra']['all_ew']
            for sign,key in ((-1.,'10'),(1.,threshold)):
                for i,y in rows[key]['rates_fb']:
                    rates['irreducible'].flat[i]+=sign*y
        if scenario in (*DIRECT_EW_PEAK,'simulated_ew_peak_up','simulated_ew_peak_down','simulated_ew_tail_up','simulated_ew_tail_down'):
            from ew_covariance import components,direction
            ew,event,hard,_=components(pack)
            if '_peak_' in scenario:
                mask=[]
                for fl in arc['flavours']:
                    w=next(r for r in shapes if r['mass_gev']==125)['selected'][fl]['central68_halfwidth_gev']
                    left,right=windows(edges,np.array([w]),np.array([125.]))[:,0]
                    mask.append((np.arange(nb)>=left)&(np.arange(nb)<right))
            else:
                center=.5*(edges[:-1]+edges[1:])
                mask=[((center>=110)&(center<120))|((center>=130)&(center<160))]*nf
            shift=direction(mask,event+hard)
            sign=1 if scenario.endswith('up') else -1
            delta=np.maximum(0.,ew+sign*shift)-ew
            if scenario in DIRECT_EW_PEAK:
                # Signed native cells unrelated to the peak keep their central estimate.
                delta=np.where(shift!=0.,delta,0.)
            rates['irreducible']+=delta.reshape(nf,nb)
        if scenario in ('simulated_electron_fakes','simulated_correlated_fakes'):
            fake=read_json(HIST/'fourlepton_controls/fake-shapes.json')
            np.testing.assert_array_equal(edges,fake['mass_edges_gev'])
            correlation='correlated' if scenario=='simulated_correlated_fakes' else 'independent'
            for sample in ('wzj','zlightcharm_jj'):
                for i,v in fake['scenarios'][sample+'/1.0/'+correlation]['rates_fb']:
                    rates['irreducible'].flat[i]+=v
    out=[]; relative=[]
    for i,flavour in enumerate(arc["flavours"]):
        sample=sorted(shapes,key=lambda r:r["mass_gev"])
        wm=[r["mass_gev"] for r in sample]; sigma=[r["selected"][flavour]["central68_halfwidth_gev"] for r in sample]
        source=rates["signal"][i].copy()
        if scenario=="simulated_lhc_response":
            source*=read_json(HERE/"lhc-response.json")["fourlepton"]["relative_signal_for_equal_z"]
        if scenario=="gem_4e_response" and flavour=="4e":
            historical=1.2/6.5
            pure_ggf=0.765300/(27.615862*.2553)
            source*=historical/pure_ggf
        lep_bkg=rates["irreducible"][i]
        if scenario=="simulated_mixed_zz" and flavour=="2e2mu":
            # Only the quark/gluon continuum is changed. The disjoint rare
            # spectra already accumulated above keep their own normalizations.
            extra=np.zeros(nb)
            for r in arc["samples"]:
                if r["category"]=="irreducible":
                    for idx,y in r["rates_fb"]:
                        if idx//nb==i:extra[idx%nb]+=.63*y
            lep_bkg=lep_bkg+extra
        if scenario=="simulated_sdc_background":
            # The SDC 120 and 130 GeV background comparisons both gave
            # a factor near two. Interpolate this stress back to one at 140.
            mid=(edges[:-1]+edges[1:])/2
            lep_bkg=lep_bkg*np.interp(mid,[130.,140.],[2.,1.])
        comp=component(flavour,source,lep_bkg,edges,np.interp(masses,wm,sigma),masses)
        spectra={}
        for r in sample:
            rates_mass=np.zeros(nb)
            for index,val in r["rates_fb"]:
                if index//nb==i:rates_mass[index%nb]+=val
            spectra[r["mass_gev"]]=rates_mass
        relative.append(mass_strength(masses,lambda m:edges-m,spectra,comp))
        comp["lo"][masses<110]=comp["hi"][masses<110]=0
        out.append(comp)
    return out,relative


def calendar(lumi,extend=False):
    import datetime as dt
    file=HERE/"ssc-mock-luminosity.csv"
    with file.open() as stream: rows=list(csv.DictReader(stream))
    result={}
    for label,key in [("lhc_like","cms_scaled_cumulative_fb_inv"),("ssc_plan","slower_ssc_cumulative_fb_inv")]:
        data=next((dt.date.fromisoformat(r["ssc_date"]) for r in rows if float(r[key])>=lumi),None)
        result[label]=None
        extrapolated=False
        if data is None and extend:
            # The final season reaches design instantaneous luminosity. Repeat
            # its daily activity pattern at 10 usable fb^-1 per following year.
            last=dt.date.fromisoformat(rows[-1]["ssc_date"])
            total=float(rows[-1][key]);jump=int(max(0,(lumi-total-1e-12)//10.))
            year=last.year+1+jump;total+=10.*jump
            final=[r for r in rows if r["ssc_date"].startswith(str(last.year))]
            activity=np.asarray([float(row["cms_scaled_daily_fb_inv"]) for row in final])
            cumulative=total+10.*activity.cumsum()/activity.sum()
            i=min(np.searchsorted(cumulative,lumi-1e-12),len(final)-1)
            month,day=map(int,final[i]["ssc_date"].split("-")[1:])
            data=dt.date(year,month,day);extrapolated=True
        if data:
            ready=data+dt.timedelta(days=16)
            seminar=next(d for year in (ready.year,ready.year+1) for d in
                         (dt.date(year,7,4),dt.date(year,12,13)) if d>=ready)
            result[label]={"data":data.isoformat(),"seminar":seminar.isoformat()}
            if extrapolated:result[label]["extrapolated_at_design"]=True
    return result
