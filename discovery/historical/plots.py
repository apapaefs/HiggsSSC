"""Plot the expected invariant masses and selected photon observables for one SSC detector."""
import argparse
import csv
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "diphoton"))
from signal_rates import FLAVOURS, STAGES, measurements

PDF_META = {"CreationDate": None, "ModDate": None}
PHOTONS = {
    "bkg_prompt_aa": r"Direct $\gamma\gamma$", "bkg_loop_gg_aa": r"$gg\to\gamma\gamma$",
    "bkg_gamma_j": r"$\gamma j$", "bkg_dijet_double_fake": r"$jj$",
    "bkg_dy_ee": r"$ee$", "w_gamma": r"$W\gamma$", "z_gamma": r"$Z\gamma$",
    "w_gammagamma": r"$W\gamma\gamma$", "z_gammagamma": r"$Z\gamma\gamma$",
    "tt_gammagamma": r"$t\bar t\gamma\gamma$",
}
COLOURS = ["#7da8bf", "#417492", "#e6a764", "#c3824c", "#9fadb1",
           "#81bca8", "#5e987f", "#b6a8c7", "#9074a5", "#bb869b"]
MODES = ["gg_h", "vbf_h", "wp_h", "wm_h", "z_h", "gg_z_h", "tt_h"]


def rows_to_csv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def stacked(ax, edges, groups, labels, colors, signal, error=None):
    baseline = np.zeros(len(edges)-1)
    for group, label, color in zip(groups, labels, colors):
        top = baseline + group
        ax.stairs(top, edges, baseline=baseline, fill=True, label=label,
                  facecolor=color, linewidth=.35, edgecolor="white")
        baseline = top
    if error is not None:
        ax.stairs(baseline+error, edges, baseline=baseline-error, fill=True,
                  color="none", edgecolor=".3", linewidth=.0, hatch="////", label="Background MC error")
    ax.stairs(baseline, edges, color="#333333", linewidth=.7)
    ax.stairs(baseline + signal, edges, color="#931c2e", linewidth=1.5, label=r"$S+B$, $m_H=125$ GeV")
    ax.tick_params(direction="in", top=True, right=True)


def photon_mass(folder, output, lumi):
    bg = np.genfromtxt(folder / "background-spectra.csv", names=True, delimiter=",")
    sig = np.genfromtxt(folder / "signal-spectra.csv", names=True, delimiter=",", dtype=None, encoding="utf-8")
    hist = sig[sig["selection"] == "gem_approximation"]
    np.testing.assert_array_equal(bg["low_gev"], hist["low_gev"])
    np.testing.assert_allclose(sum(bg[k] for k in PHOTONS), bg["total_fb"])
    edges = np.r_[bg["low_gev"], bg["high_gev"][-1]]
    signal = sum(hist[k] for k in MODES)
    with np.load(folder / "background-variations.npz", allow_pickle=False) as covariance:
        # Keep the finite-transfer uncertainty as a separate correlated uncertainty in the tables.
        error = np.sqrt(np.maximum(0., np.diag(covariance["nominal_cov"])))
        transfer = np.sqrt(np.maximum(0., np.diag(covariance["nominal_transfer_cov"])))
    rows = [dict(low_gev=lo, high_gev=hi, **{k: bg[k][i] for k in PHOTONS},
                 background_mc_se_fb=error[i], common_isolation_mc_se_fb=transfer[i],
                 signal_fb=signal[i], background_fb=bg["total_fb"][i])
            for i, (lo,hi) in enumerate(zip(edges[:-1], edges[1:]))]
    rows_to_csv(output / "diphoton-mass.csv", rows)
    fig, (ax, peak) = plt.subplots(2, 1, figsize=(8, 6.2), sharex=True, layout="constrained",
                                   gridspec_kw={"height_ratios": [3.5, 1.1]})
    stacked(ax, edges, [lumi*bg[k] for k in PHOTONS], list(PHOTONS.values()), COLOURS, lumi*signal, lumi*error)
    visible = (edges[:-1]>=80)&(edges[1:]<=160)
    ax.set(xlim=(80,160),ylim=(0,1.14*lumi*np.max((bg["total_fb"]+error+signal)[visible])), ylabel="Expected events / GeV", title=rf"SSC expectation, $\sqrt{{s}}=40$ TeV, {lumi:g} fb$^{{-1}}$")
    ax.legend(ncols=3, frameon=False, fontsize=8, loc="upper right")
    peak.stairs(lumi*signal, edges, color="#931c2e", linewidth=1.5)
    peak.axhline(0, color=".45", linewidth=.6)
    peak.set(ylabel=r"$(S+B)-B$" + "\n[events / GeV]", xlabel=r"$m_{\gamma\gamma}$ [GeV]")
    peak.tick_params(direction="in", top=True, right=True)
    fig.savefig(output / "diphoton-mass.pdf", metadata=PDF_META)
    plt.close(fig)


def photon_observables(events, outputs, folder):
    """Use each parent integration's signed-weight denominator and the released mode rates."""
    with np.load(events, allow_pickle=False) as source:
        receipts = json.loads(str(source["metadata"]))
        data = source["values"]
        columns = source["columns"].tolist()
    rates = json.loads((folder / "mode-rates.json").read_text())
    parents = {}
    start = 0
    for part in receipts:
        rows = data[start:start+part["saved"]]
        parents.setdefault(part["parent"], []).append((part, rows))
        start += len(rows)
    if start != len(data):
        raise ValueError("Photon observable packets disagree with the number of showered events")
    definitions = {"subleading_pt": np.arange(15., 151., 5.), "abs_cos_theta": np.linspace(0,1,21)}
    shapes = {name:{mode:np.zeros(len(edges)-1) for mode in MODES} for name,edges in definitions.items()}
    for mode in MODES:
        for flavour in FLAVOURS:
            parts = parents.pop("signal_"+mode+"_"+flavour)
            denominator = sum(p["signed_attempted"]*p["weight_scale"] for p,_ in parts)
            attempts = sum(p["n"] for p,_ in parts)
            fraction = attempts/rates[mode]["generated"]
            cross_section = 1000*rates[mode]["production_pb"]*rates[mode]["branching_fraction"]
            for p, rows in parts:
                x = dict(zip(columns, rows.T))
                stage = measurements(x)
                weight = x["weight"]*p["weight_scale"]*fraction*cross_section/denominator
                observables = (("subleading_pt", np.minimum(x["pt1"],x["pt2"]), "trigger"),
                               ("abs_cos_theta", x["abscos"], "photon_id"))
                for name, values, selection in observables:
                    edges = definitions[name]
                    # Include the pT overflow in the last displayed bin.
                    values = np.minimum(values, np.nextafter(edges[-1], -np.inf))
                    shapes[name][mode] += np.histogram(values,edges,weights=weight*stage[:,STAGES.index(selection)])[0]
        np.testing.assert_allclose(shapes["subleading_pt"][mode].sum(),rates[mode]["rates_fb"]["trigger"],rtol=1e-9)
        np.testing.assert_allclose(shapes["abs_cos_theta"][mode].sum(),rates[mode]["rates_fb"]["photon_id"],rtol=1e-9)
    if parents:
        raise ValueError("Unexpected production mode in photon packets")
    rows = []
    for name, edges in definitions.items():
        for i,(lo,hi) in enumerate(zip(edges[:-1], edges[1:])):
            rows.append(dict(observable=name,low=lo,high=hi,**{k:shapes[name][k][i] for k in MODES}))
    rows_to_csv(outputs/"diphoton-observables.csv",rows)
    fig, axes = plt.subplots(1,2,figsize=(8.1,3.55),layout="constrained")
    for ax, (name, edges), label in zip(axes, definitions.items(),
            (r"Subleading photon $p_T$ [GeV]",r"$|\cos\theta^*_{\rm CS}|$")):
        shape = sum(shapes[name].values())
        ax.stairs(shape/np.diff(edges), edges, color="#236b8c", fill=True, alpha=.8)
        ax.set(xlabel=label, xlim=(edges[0],edges[-1]), ylim=(0,None))
        ax.tick_params(direction="in",top=True,right=True)
    axes[0].set(ylabel="Signal cross section [fb/GeV]",title="After cuts and trigger")
    axes[0].text(.98,.92,"Final bin includes overflow",ha="right",va="top",transform=axes[0].transAxes,fontsize=8)
    axes[1].set(ylabel=r"$\mathrm{d}\sigma_{S}/\mathrm{d}|\cos\theta^*|$ [fb]",title="Before the angular cut")
    axes[1].axvline(.7,color=".20",ls="--",lw=1,label="GEM cut")
    axes[1].legend(frameon=False,fontsize=8)
    fig.savefig(outputs/"diphoton-observables.pdf",metadata=PDF_META)
    plt.close(fig)


def sideband_validation(folder, output):
    with (folder / "sidebands.csv").open() as stream:
        selected = [r for r in csv.DictReader(stream)
                    if r["scenario"]=="nominal" and r["samples"]=="pooled"]
    fig, (left,right) = plt.subplots(1,2,figsize=(8.5,3.7),layout="constrained")
    for degree, color in (("2","#22577a"),("3","#b26b3c")):
        rows = [r for r in selected if r["degree"]==degree]
        if len(rows)!=161:
            raise ValueError("Expected 161 trial masses for the pooled shape test")
        m = [float(r["mass_gev"]) for r in rows]
        y = np.array([float(r["spurious"]) for r in rows])
        e = np.array([float(r["mc_se"]) for r in rows])
        left.plot(m, y, color=color, lw=1.3, label="Quadratic" if degree=="2" else "Cubic")
        left.fill_between(m,y-e,y+e,color=color,alpha=.14)
    left.axhline(0, color=".35",ls=":",lw=.8)
    left.axhline(.2,color=".5",ls="--",lw=.8)
    left.axhline(-.2,color=".5",ls="--",lw=.8)
    left.axvline(125,color=".5",ls=":",lw=.8)
    left.set(xlabel="Tested Higgs mass [GeV]",ylabel="Fitted background-only signal / SM yield",
             xlim=(80,160),title="Inclusive continuum closure")
    left.legend(frameon=False,fontsize=8)
    zee = json.loads((HERE/"diphoton/zee.json").read_text())
    edges = np.array(zee["mass_edges_gev"])
    values = list(zee["half_spectra_fb"].values())
    # Aggregate each two adjacent one-GeV bins for this finite-sample validation.
    for i,(color,value) in enumerate(zip(("#22577a","#b26b3c"),values)):
        density=np.asarray(value).reshape(-1,2).sum(axis=1)/2
        right.stairs(density,edges[::2],color=color,label=f"Event half {i+1}",lw=1.3)
    for boundary in (81.1876,101.1876):
        right.axvline(boundary,color=".5",ls=":",lw=.8)
    right.set(xlim=(76,108),xlabel=r"$m_{\gamma\gamma}$ [GeV]",ylabel="Selected dielectron density [fb/GeV]",
              title="Electron-veto control")
    right.legend(frameon=False,fontsize=8)
    for ax in (left,right):
        ax.tick_params(direction="in",top=True,right=True)
    fig.savefig(output/"sideband-validation.pdf",metadata=PDF_META)
    plt.close(fig)


def empty_heavy_flavour():
    data=json.loads((HERE/"fourlepton/hf.json").read_text())
    zeros={}
    for name,sample in data["processes"].items():
        if sample["windows_gev"]["(100, 170)"]["candidate_sources"]!=0:
            raise ValueError(f"Project the nonempty heavy-flavour sample {name} in mass and observable bins")
        zeros[name]={"rates_fb":[],"source_covariance_fb2":[]}
    return zeros


def control_spectra(source,prefix):
    controls=json.loads(source.read_text())
    if prefix:
        # This benchmark and its calibrated discovery records freeze the same five rare processes.
        frozen=json.loads((HERE/"reach/prefix-200k/prompt.json").read_text())
        for field in ("mass_edges_gev","flavours"):
            if frozen[field]!=controls[field]:
                raise ValueError("Changed control binning for the fixed prefix")
        controls.update(frozen)
    return controls


def mass_response(source,output):
    modern=json.loads((source/"mass-templates.json").read_text())["templates"]
    vintage=np.genfromtxt(source.parent/"gem/mass-response.csv",delimiter=",",names=True)
    studies=[("Independent ggF and GEM-era cuts",
              [[r[k] for r in modern] for k in ("mass_gev","efficiency","efficiency_mc_se","core_width_gev","width_mc_se_gev")]),
             ("Vintage signal and detector model",
              [vintage[k] for k in ("mass_gev","acceptance","acceptance_mc_se","core_width_gev","core_width_mc_se_gev")])]
    fig,axes=plt.subplots(1,2,figsize=(8.3,3.4),layout="constrained")
    rows=[]
    for (label,arrays),color,marker in zip(studies,("#20658a","#ab643e"),("o","s")):
        masses,acc,da,width,dw=map(np.asarray,arrays)
        anchor,=np.nonzero(masses==125)[0]
        ratio=acc/acc[anchor]
        unc=ratio*np.hypot(da/acc,da[anchor]/acc[anchor])
        unc[anchor]=0.
        for m,a,ea,w,ew,t,et in zip(masses,acc,da,width,dw,ratio,unc):
            rows.append(dict(calculation=label,mass_gev=m,efficiency=a,efficiency_mc_se=ea,
                             efficiency_over_125=t,efficiency_over_125_mc_se=et,width_gev=w,width_mc_se_gev=ew))
        for ax,y,err in zip(axes,(ratio,width),(unc,dw)):
            ax.errorbar(masses,y,yerr=err,marker=marker,mfc="white",ms=4,color=color,
                        lw=1.15,capsize=2,label=label)
    axes[0].set_ylabel("Efficiency relative to 125 GeV")
    axes[1].set_ylabel(r"Diphoton core half-width [GeV]")
    axes[0].legend(frameon=False,fontsize=7.5,loc="lower right")
    for ax in axes:
        ax.set(xlabel=r"Generated Higgs mass [GeV]",xlim=(77,163))
        ax.tick_params(direction="in",top=True,right=True)
    fig.suptitle(r"Mass dependence of the diphoton response, $\sqrt{s}=40$ TeV",fontsize=11)
    rows_to_csv(output/"mass-response.csv",rows)
    fig.savefig(output/"mass-response.pdf",metadata=PDF_META)
    plt.close(fig)


def fourlepton_mass(archives, controls, output, lumi, study="fourlepton"):
    freeze_five=study in ("prefix","full-five")
    arc = json.loads(archives.read_text())
    pack = control_spectra(controls,freeze_five)
    if pack["pending_samples"] and not freeze_five:
        raise ValueError("Incomplete rare and control production: "+", ".join(pack["pending_samples"]))
    edges = np.array(arc["mass_edges_gev"])
    np.testing.assert_array_equal(edges,pack["mass_edges_gev"])
    if arc["flavours"] != pack["flavours"]:
        raise ValueError("Inconsistent four-lepton flavour order")
    names = arc["flavours"]
    bins = len(edges)-1
    processes = {}
    groups = {}
    for sample in arc["samples"]:
        mode = sample["sample"]
        groups[mode] = sample["category"]
        processes[mode] = sample
    for sample in pack["prompt_samples"]:
        mode = sample["generation"]["name"]
        if mode in processes:
            raise ValueError(f"Duplicate process {mode}")
        groups[mode] = "ew4ljj" if mode.startswith("ew4ljj") else ("ttZ" if mode=="ttz" else "VVV")
        processes[mode] = sample
    for sample in pack["control_samples"]:
        mode=sample["generation"]["name"]
        if mode in processes:
            raise ValueError(f"Duplicate control sample {mode}")
        groups[mode]="other_tight"
        processes[mode]=sample
    for name,sample in empty_heavy_flavour().items():
        groups[name]="other_tight"
        processes[name]=sample
    rates = {}
    total_cov = np.zeros((len(names)*bins,len(names)*bins))
    for process, sample in processes.items():
        x=np.zeros((len(names),bins))
        for cell, rate in sample["rates_fb"]:
            x.flat[cell] += rate
        rates[process] = x
        if groups[process] != "signal":
            for c,d,val in sample["source_covariance_fb2"]:
                total_cov[c,d] += val
                if c != d:
                    total_cov[d,c] += val
    # A hard-rate integral can normalise several flavour samples simultaneously.
    # Its one-standard-deviation derivative carries the cross-flavour covariance.
    for nuisance in pack.get("shared_normalizations", []):
        shift = np.zeros(len(names)*bins)
        for process, derivative in nuisance["derivatives_fb"].items():
            if groups[process] != "ew4ljj":
                raise ValueError(f"Unexpected hard-rate variation for {process}")
            for cell, value in derivative:
                shift[cell] += value
        total_cov += np.outer(shift, shift)
    rows = []
    for k,flavour in enumerate(names):
        for i,(lo,hi) in enumerate(zip(edges[:-1],edges[1:])):
            rows.append(dict(flavour=flavour,low_gev=lo,high_gev=hi,background_mc_se_fb=np.sqrt(max(0.,total_cov[k*bins+i,k*bins+i])),**{p:x[k,i] for p,x in rates.items()}))
    stem=study+"-mass"
    rows_to_csv(output/(stem+".csv"),rows)
    # Two GeV display bins reduce fluctuations from sparse half-GeV templates.
    group_yields = {}
    for p, values in rates.items():
        if groups[p] not in group_yields:
            group_yields[groups[p]] = np.zeros((len(names),bins//4))
        group_yields[groups[p]] += lumi*values.reshape(len(names),bins//4,4).sum(axis=-1)
    descriptions = {"irreducible":r"$q\bar q,gg\to4\ell$","ttZ":r"$t\bar tZ$",
                    "VVV":"Triboson","ew4ljj":r"EW $4\ell jj$","other_tight":"Other tight leptons"}
    cats = [g for g in descriptions if g in group_yields]
    labels = [descriptions[g] for g in cats]
    fig, axes=plt.subplots(2,2,figsize=(8.5,6.3),sharex=True,layout="constrained")
    for k, (ax, title) in enumerate(zip(axes.flat, (r"$4e$",r"$4\mu$",r"$2e2\mu$","Combined"))):
        def channel(a):
            return a[k] if k<len(names) else a.sum(axis=0)
        # A single source collision can populate multiple flavour hypotheses.
        # Sum off-diagonal covariances before taking each displayed uncertainty.
        components = [k] if k < len(names) else range(len(names))
        error = []
        for i in range(bins//4):
            cells = [f*bins+4*i+j for f in components for j in range(4)]
            error.append(lumi*np.sqrt(max(0.,total_cov[np.ix_(cells,cells)].sum())))
        stacked(ax, edges[::4], [channel(group_yields[g]) for g in cats],labels,COLOURS[:len(cats)],
                channel(group_yields["signal"]),np.array(error))
        visible=(edges[::4][:-1]>=110)&(edges[::4][1:]<=160)
        total=sum(channel(group_yields[g]) for g in cats)+channel(group_yields["signal"])
        ax.set(xlim=(110,160),ylim=(0,1.2*np.max((total+error)[visible])),title=title)
    axes[0,0].set_ylabel("Expected events / 2 GeV")
    axes[1,0].set_ylabel("Expected events / 2 GeV")
    for ax in axes[-1]:
        ax.set_xlabel(r"$m_{4\ell}$ [GeV]")
    axes[0,1].legend(frameon=False,fontsize=7,loc="upper right")
    detail="Prompt backgrounds, instrumental transfer factors treated separately"
    if study=="weighted-ew":
        detail=r"Full quark continuum and eight rare prompt processes, matrix-element-weighted EW $4\ell jj$"
    if study=="direct-ew-lepton":
        detail=r"Full quark continuum and eight rare prompt processes, directly generated EW $4\ell jj$"
    if freeze_five:
        detail=r"First 200,000 $q\bar q$ showers per flavour" if study=="prefix" else r"Full $q\bar q$ samples, five rare prompt processes"
        if pack["pending_samples"]:
            detail+=", "+str(len(pack["pending_samples"]))+r" EW $4\ell jj$ samples excluded"
    fig.suptitle(rf"SSC expectation, $\sqrt{{s}}=40$ TeV, {lumi:g} fb$^{{-1}}$" + "\n" + detail,fontsize=12)
    fig.savefig(output/(stem+".pdf"), metadata=PDF_META)
    plt.close(fig)


def fake_controls(source, output, lumi):
    data=json.loads((source/"fake-shapes.json").read_text())
    edges=np.asarray(data["mass_edges_gev"])
    bins=len(edges)-1
    rows=[]
    fig,axes=plt.subplots(1,2,figsize=(8.1,3.6),sharey=True,layout="constrained")
    processes={"zlightcharm_jj":r"$Z+$light/charm jets","wzj":r"$WZ+j$","zgamma":r"$Z\gamma$"}
    for (condition,ax) in zip(("independent","correlated"),axes):
        for (name,label),color in zip(processes.items(),COLOURS[1::3]):
            sample=data["scenarios"][name+"/1.0/"+condition]
            rates=np.zeros((len(data["flavours"]),bins))
            for cell,value in sample["rates_fb"]:
                rates.flat[cell]+=value
            for k,flavour in enumerate(data["flavours"]):
                for i,(lo,hi) in enumerate(zip(edges[:-1],edges[1:])):
                    rows.append(dict(correlation=condition,process=name,flavour=flavour,
                                     low_gev=lo,high_gev=hi,conditional_rate_fb=rates[k,i]))
            y=lumi*rates.sum(axis=0).reshape(-1,4).sum(axis=-1)
            ax.stairs(np.where(y>0,y,np.nan),edges[::4],color=color,lw=1.7,label=label)
        ax.set(yscale="log",xlim=(110,160),xlabel=r"$m_{4\ell}$ [GeV]",
               title="Independent jets" if condition=="independent" else "Fully correlated jets")
        ax.tick_params(direction="in",top=True,right=True)
    axes[0].set_ylabel("Conditional events / 2 GeV")
    axes[1].legend(frameon=False,fontsize=8)
    fig.suptitle(rf"Jet-to-electron control spectra, $\sqrt{{s}}=40$ TeV, {lumi:g} fb$^{{-1}}$" +
                 "\n" +r"Full jet momentum, $P(j\to e)=1/123{,}750$",fontsize=11)
    rows_to_csv(output/"fake-mass.csv",rows)
    fig.savefig(output/"fake-mass.pdf",metadata=PDF_META)
    plt.close(fig)


def fourlepton_observables(source, output, lumi, study="fourlepton"):
    freeze_five=study in ("prefix","full-five")
    data = json.loads(source.read_text())
    if data["mass_range_gev"]!=[110,160] or data["flavours"]!=["4e","4mu","2e2mu"]:
        raise ValueError("Unexpected flavour order or mass range in the four-lepton observable projection")
    samples=list(data["samples"])
    archived=source.with_name("archive-spectra.json")
    if not archived.is_file():
        archived=source.with_name("archive-prefix200k.json")
    mass_data=json.loads(archived.read_text())
    expected={s["sample"] for s in mass_data["samples"]}
    rare_dir = source.parent.parent / "fourlepton_controls"
    if study == "direct-ew-lepton":
        from fourlepton.observables import project_candidates
        direct = rare_dir / "direct-20261208"
        controls = control_spectra(direct / "spectra.json", False)
        for row in controls["prompt_samples"]:
            generation = row["generation"]
            name = generation["name"]
            if name.startswith("ew4ljj_"):
                folder = direct / name
                scale = 1000 * generation["cross_section_pb"] / generation["generated"]
                samples.append(project_candidates(name, "extra_prompt", folder / "gem.csv",
                                                  folder / "observables.csv", scale))
    else:
        controls=control_spectra(rare_dir/("spectra-importance.json" if study=="weighted-ew" else "spectra.json"),freeze_five)
    expected.update(s["generation"]["name"] for s in controls["prompt_samples"])
    if freeze_five:
        samples=[s for s in samples if s["name"] not in controls["pending_samples"]]
    missing=expected.difference(s["name"] for s in samples)
    if missing or (not freeze_five and controls["pending_samples"]):
        raise ValueError("Four-lepton observable projections unavailable for "+
                         ", ".join(sorted(missing.union(controls["pending_samples"]))))
    if study in ("weighted-ew", "direct-ew-lepton"):
        # Marginalising each variable recovers exactly the experimental-mass selection,
        # including correlations between flavour hypotheses for the same hard event.
        mass_samples={s["sample"]:s for s in mass_data["samples"]}
        mass_samples.update({s["generation"]["name"]:s for s in controls["prompt_samples"]})
        mass_edges=np.asarray(mass_data["mass_edges_gev"])
        rows=[]
        for sample in samples:
            name=sample["name"]
            reference=flavour_moments(mass_samples[name],mass_edges,(110,160))
            for key,obs in sample["observables"].items():
                actual=flavour_moments(obs,data["edges_gev"][key])
                for x,y in zip(actual,reference):
                    np.testing.assert_allclose(x,y,atol=2e-12,rtol=2e-10,err_msg=name+" "+key)
                rows.append(dict(process=name,observable=key,accepted_fb=reference[0].sum(),
                                 max_flavour_rate_difference_fb=np.max(abs(actual[0]-reference[0])),
                                 max_flavour_covariance_difference_fb2=np.max(abs(actual[1]-reference[1]))))
        rows_to_csv(output/(study+"-observable-validation.csv"),rows)
    zeros=empty_heavy_flavour()
    for sample in controls["control_samples"]:
        if sample["windows"]["110-160"]["candidate_sources"]:
            raise ValueError("Provide selected observables for "+sample["generation"]["name"])
        zeros[sample["generation"]["name"]]={"rates_fb":[]}
    for name,cells in zeros.items():
        if name not in {s["name"] for s in samples}:
            samples.append(dict(name=name,category="other_tight",
                                observables={k:cells for k in data["edges_gev"]}))
    labels = {"z2_gev": r"$m_{Z_2}$ [GeV]", "softest_pt_gev": r"Softest lepton $p_T$ [GeV]"}
    fig, axes = plt.subplots(1, 2, figsize=(8.1, 3.7), layout="constrained")
    rows = []
    for ax, (key, label) in zip(axes, labels.items()):
        edges = np.asarray(data["edges_gev"][key])
        absolute = {}
        bins = len(edges)-1
        groups = {}
        for sample in samples:
            process = sample["name"]
            if process in absolute:
                raise ValueError(f"Duplicate observable sample {process}")
            values = np.zeros((3,bins))
            for cell, rate in sample["observables"][key]["rates_fb"]:
                values.flat[cell] += rate
            absolute[process] = values
            category = sample["category"]
            if category == "signal":
                group = "signal"
            elif category == "irreducible":
                group = "continuum"
            elif process.startswith("ew4ljj"):
                group = "ew4ljj"
            elif process == "ttz":
                group = "ttZ"
            elif process in ("wwz","wzz","zzz","zzz_invisible"):
                group = "triboson"
            else:
                group = "reducible"
            if group not in groups:
                groups[group] = np.zeros(bins)
            groups[group] += lumi*values.sum(axis=0)/np.diff(edges)
        for k,flavour in enumerate(("4e","4mu","2e2mu")):
            for i,(lo,hi) in enumerate(zip(edges[:-1],edges[1:])):
                rows.append(dict(observable=key,flavour=flavour,low_gev=lo,high_gev=hi,
                                 **{name:x[k,i] for name,x in absolute.items()}))
        group_labels = {"continuum":r"$q\bar q,gg\to4\ell$", "ttZ":r"$t\bar tZ$",
                        "ew4ljj":r"EW $4\ell jj$", "triboson":"Triboson", "reducible":"Other tight leptons"}
        order = ("continuum", "ttZ", "triboson", "ew4ljj", "reducible") if study == "direct-ew-lepton" else group_labels
        background = [g for g in order if g in groups]
        stacked(ax, edges, [groups[g] for g in background], [group_labels[g] for g in background],
                COLOURS[:len(background)], groups["signal"])
        ax.set(xlabel=label,ylabel="Expected events / GeV",xlim=(0,100 if key=="z2_gev" else 80))
    axes[1].legend(frameon=False,fontsize=7)
    title=rf"SSC expectation, {lumi:g} fb$^{{-1}}$, $110\leq m_{{4\ell}}<160$ GeV"
    if study=="weighted-ew":
        title+="\n"+r"Full quark continuum and eight rare prompt processes, matrix-element-weighted EW $4\ell jj$"
    if study=="direct-ew-lepton":
        title+="\n"+r"Full quark continuum and eight rare prompt processes, directly generated EW $4\ell jj$"
    if freeze_five:
        title+="\n"+(r"First 200,000 $q\bar q$ showers per flavour" if study=="prefix" else r"Full $q\bar q$ samples, five rare prompt processes")
        nmissing=len(missing.union(controls["pending_samples"]))
        if nmissing:
            title+=f", {nmissing} prompt samples excluded"
    fig.suptitle(title,fontsize=12)
    stem=study+"-observables"
    rows_to_csv(output/(stem+".csv"),rows)
    fig.savefig(output/(stem+".pdf"),metadata=PDF_META)
    plt.close(fig)


def direct_lepton_figures(output, historical=HERE):
    """Write the direct-sample four-lepton mass and kinematic plots at design exposure."""
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    continuum = historical / "fourlepton"
    rare = historical / "fourlepton_controls/direct-20261208/spectra.json"
    fourlepton_mass(continuum / "archive-spectra.json", rare, output, 10., study="direct-ew-lepton")
    fourlepton_observables(continuum / "observables.json", output, 10., study="direct-ew-lepton")


def flavour_moments(sample,edges,mass_range=None):
    bins=len(edges)-1
    valid=np.ones(bins,dtype=bool)
    if mass_range is not None:
        valid=(np.asarray(edges[:-1])>=mass_range[0])&(np.asarray(edges[1:])<=mass_range[1])
    rates=np.zeros(3)
    covariance=np.zeros((3,3))
    for cell,value in sample["rates_fb"]:
        if valid[cell%bins]:
            rates[cell//bins]+=value
    for i,j,value in sample["source_covariance_fb2"]:
        if valid[i%bins] and valid[j%bins]:
            covariance[i//bins,j//bins]+=value
            if i!=j:
                covariance[j//bins,i//bins]+=value
    return rates,covariance


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("channel",choices=("diphoton","observables","fourlepton","fourlepton-observables",
                                     "fourlepton-prefix","fourlepton-prefix-observables","fourlepton-full-five",
                                     "fourlepton-full-five-observables","sideband","fake-controls",
                                     "fourlepton-weighted-ew","fourlepton-weighted-ew-observables","mass-response"))
    p.add_argument("--input",type=Path)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--luminosity",type=float,default=10.)
    args=p.parse_args()
    if args.input is None:
        args.input=HERE/("fourlepton" if args.channel.startswith("fourlepton") else
                         "fourlepton_controls" if args.channel=="fake-controls" else "diphoton")
    args.output.mkdir(parents=True,exist_ok=True)
    if args.channel=="diphoton":
        photon_mass(args.input,args.output,args.luminosity)
    elif args.channel=="mass-response":
        mass_response(args.input,args.output)
    elif args.channel=="fourlepton":
        fourlepton_mass(args.input/"archive-spectra.json",args.input.parent/"fourlepton_controls/spectra.json",
                        args.output,args.luminosity)
    elif args.channel=="fourlepton-prefix":
        fourlepton_mass(args.input/"archive-prefix200k.json",args.input.parent/"fourlepton_controls/spectra.json",
                        args.output,args.luminosity,study="prefix")
    elif args.channel=="fourlepton-prefix-observables":
        fourlepton_observables(args.input/"observables-prefix200k.json",args.output,args.luminosity,study="prefix")
    elif args.channel=="fourlepton-full-five":
        fourlepton_mass(args.input/"archive-spectra.json",args.input.parent/"fourlepton_controls/spectra.json",
                        args.output,args.luminosity,study="full-five")
    elif args.channel=="fourlepton-full-five-observables":
        fourlepton_observables(args.input/"observables.json",args.output,args.luminosity,study="full-five")
    elif args.channel=="fourlepton-weighted-ew":
        fourlepton_mass(args.input/"archive-spectra.json",args.input.parent/"fourlepton_controls/spectra-importance.json",
                        args.output,args.luminosity,study="weighted-ew")
    elif args.channel=="fourlepton-weighted-ew-observables":
        fourlepton_observables(args.input/"observables-importance.json",args.output,args.luminosity,study="weighted-ew")
    elif args.channel=="fake-controls":
        fake_controls(args.input,args.output,args.luminosity)
    elif args.channel=="sideband":
        sideband_validation(args.input,args.output)
    elif args.channel=="fourlepton-observables":
        fourlepton_observables(args.input/"observables.json",args.output,args.luminosity)
    else:
        photon_observables(HERE/"diphoton/signal-events.npz",args.output,args.input)
