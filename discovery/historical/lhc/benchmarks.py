"""Rebuild the LHC composition and public-table cross-checks without network access."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import ndtr

HERE = Path(__file__).resolve().parent
SSC_POOL = HERE.parents[1] / "mass_scan/gem_range/projection/pooled.npz"
WINDOWS = ((100, 160), (120, 130))
CATEGORIES = ("prompt plus dielectron", "photon + jet", "dijet")
PAPER = "https://arxiv.org/pdf/1207.7214"
ATLAS_NOTE = "https://inspirehep.net/files/36b6003c36572a991298b29c8d0f6633"
CMS = "https://cms-results.web.cern.ch/cms-results/public-results/publications/HIG-12-028/"
CSC = "https://cds.cern.ch/record/1159618/files/Higgs%20Boson%20%28p1197%29.pdf"


def percentage(values):
    return 100 * values / values.sum(axis=-1, keepdims=True)


def atlas_data():
    data = np.genfromtxt(HERE / "atlas-fig3.csv", names=True, delimiter=",")
    out = {}
    for low, high in WINDOWS:
        window = data[(data["low_gev"] >= low) & (data["high_gev"] <= high)]
        for key in ("7", "8", "combined"):
            sample = window if key == "combined" else window[window["energy_tev"] == int(key)]
            counts = np.array([sample[name].sum() for name in ("prompt_plus_dy", "photon_jet", "dijet")])
            out[f"{key}/{low}-{high}"] = dict(counts=counts.tolist(), percent=percentage(counts).tolist())
    return out


def ssc_composition():
    with np.load(SSC_POOL, allow_pickle=False) as pool:
        edges, samples = pool["edges_gev"], list(pool["sample"])
        groups = (("bkg_prompt_aa", "bkg_loop_gg_aa", "bkg_dy_ee"),
                  ("bkg_gamma_j",), ("bkg_dijet_double_fake",))
        rates, covariance = pool["rate_fb"], pool["covariance_fb2"]
    out = {}
    for low, high in WINDOWS:
        bins = (edges[:-1] >= low) & (edges[1:] <= high)
        inclusive, variance = [], []
        for group in groups:
            idx = [samples.index(sample) for sample in group]
            inclusive.append(rates[idx][:, bins].sum())
            variance.append(covariance[idx][:, bins][:, :, bins].sum())
        rate = np.array(inclusive)
        jacobian = (np.eye(3) - (rate/rate.sum())[:,None]) * 100 / rate.sum()
        cov_pct = jacobian @ np.diag(variance) @ jacobian.T
        out[f"{low}-{high}"] = dict(cross_sections_fb=rate.tolist(),
            percent=percentage(rate).tolist(), mc_covariance_percentage_points2=cov_pct.tolist())
    return out


def simulate_percent(rates, weights, low, high):
    # axes after average over replica are energy, sample, kinematics, flavour, mass
    rate = rates[..., low-100:high-100].sum(axis=-1)
    grouped = np.stack((rate[:,0] + rate[:,3], rate[:,1], rate[:,2]), axis=-1)
    return percentage(grouped * weights)


def transfer(born, data):
    with np.load(born, allow_pickle=False) as arr:
        np.testing.assert_array_equal(arr["processes"], ["prompt", "photon_jet", "dijet", "dielectron"])
        np.testing.assert_array_equal(arr["kinematics"], ["ATLAS","SSC"])
        np.testing.assert_array_equal(arr["flavour"], ["all_quark_dijet","outgoing_flavour"])
        np.testing.assert_array_equal(arr["energies_tev"], [7,8,40])
        rates = arr["rates_pb"]
        events = int(arr["events_per_replica"])
    mean = rates.mean(axis=2)
    n = rates.shape[2]
    # The figure groups dielectron with genuine photons. One independently fitted factor for each fake class.
    observed7 = np.array(data["7/100-160"]["percent"])
    def calculate(sample):
        raw7 = simulate_percent(sample, 1, 100, 160)[0,0,1]
        calibrated = (observed7/observed7[0])/(raw7/raw7[0])
        cases = {}
        for (lo, hi) in WINDOWS:
            raw = simulate_percent(sample, 1, lo, hi)
            corrected = simulate_percent(sample, calibrated, lo, hi)
            for e, energy in enumerate((7,8,40)):
                for k, kin in enumerate(("atlas_kinematics","ssc_kinematics")):
                    for f, fl in enumerate(("all_quark_dijet","outgoing_flavour")):
                        cases[f"{energy}/{kin}/{fl}/{lo}-{hi}"] = raw[e,k,f]
            # An LHC-only transfer. Its weights have no GEM detector interpretation.
            for e, energy in enumerate((7,8)):
                cases[f"{energy}/atlas_kinematics/calibrated_on_7TeV/{lo}-{hi}"] = corrected[e,0,1]
        return calibrated, cases
    calibration, central = calculate(mean)
    jackknife = [calculate((mean*n-rates[:,:,i])/(n-1))[1] for i in range(n)]
    out = {}
    for name, prediction in central.items():
        leave_one = np.stack([r[name] for r in jackknife])
        cov = np.cov(leave_one.T, ddof=0) * (n-1)
        row = dict(percent=prediction.tolist(), mc_se_percentage_points=np.sqrt(np.diag(cov)).tolist())
        e, kin, _, win = name.split("/")
        if kin == "atlas_kinematics" and e in ("7", "8"):
            obs = np.array(data[f"{e}/{win}"]["percent"])
            row["data_percent"] = obs.tolist()
            row["prediction_over_data"] = (prediction/obs).tolist()
        out[name] = row
    return dict(events_per_energy_process_replica=events, replicas=n,
                generated_events=events*n*3*4, lhc_only_7tev_calibration=calibration.tolist(), stages=out)


def significance(signal, background):
    return np.sqrt(2 * np.sum((signal + background) * np.log1p(signal/background) - signal))


def design_lhc():
    out = {}
    for mass, signal, background, expected in [(120,25.4,947,2.6), (130,24.1,755,2.8), (140,19.3,610,2.5)]:
        reconstructed = 10*signal/np.sqrt(10*background)
        out[f"diphoton/{mass}"] = dict(luminosity_fb_inv=10, window_signal_fb=signal,
            window_background_fb=background, published_counting_z=expected,
            reconstructed_z=reconstructed, ratio=reconstructed/expected)
    for mass, signal, zz, zbb, reference, shape in [(120,.281,.143,.055,2.8,2.6),
        (130,.816,.150,.047,7.1,6.0), (140,1.511,.163,.026,11.5,10.9)]:
        # Independent continuous Asimov count using the rounded aggregate rates.
        reconstructed = significance(30*signal, 30*(zz+zbb))
        out[f"fourlepton/{mass}"] = dict(luminosity_fb_inv=30, signal_fb=signal,
            zz_fb=zz, zbb_fb=zbb, ttbar_upper90_fb=.04, published_counting_z=reference,
            known_background_asimov_z=reconstructed, ratio_to_published_count=reconstructed/reference,
            published_profile_shape_z=shape)
    return out


def cms_categories():
    with (HERE / "cms-diphoton-categories.csv").open() as handle:
        rows = list(csv.DictReader(handle))
    # 125 GeV signal, flat local continuum, two alternative Gaussian resolutions.
    # Integrate exact bin probabilities keeping each year's signal and background separate.
    edges = np.linspace(-20, 20, 801)
    out = {}
    for width in ("sigma_eff_gev", "sigma_core_gev"):
        by_energy = {}
        for energy in (7, 8):
            selected = [r for r in rows if int(r["energy_tev"]) == energy]
            signal = np.array([float(r["n_signal"])*np.diff(ndtr(edges/float(r[width]))) for r in selected])
            background = np.array([float(r["bkg_events_per_gev"])*np.diff(edges) for r in selected])
            by_energy[str(energy)] = dict(merged_z=significance(signal.sum(axis=0), background.sum(axis=0)),
                categorized_z=significance(signal,background), selected_signal_events=signal.sum())
        combined = {key: np.hypot(*[r[key] for r in by_energy.values()]) for key in ("merged_z","categorized_z")}
        combined["relative_category_gain"] = combined["categorized_z"]/combined["merged_z"]-1
        combined["ratio_to_CMS_125p5_diphoton"] = combined["categorized_z"]/2.8
        out[width] = {**by_energy, "7plus8":combined}
    return out


def cms_open_comparison():
    source=json.loads((HERE / "cms-opendata.json").read_text())
    published={"4e":[1.36,2.7,1.2],"4mu":[2.74,5.7,.9],"2mu2e":[3.44,7.2,2.3]}
    rows={}
    q=0.
    for flavour, reference in published.items():
        totals=np.zeros(3)
        variance=np.zeros(3)
        observed=0
        expected_edu=0.
        for energy, exposure in (("7",5.1),("8",5.3)):
            samples=source["rates_and_counts"][energy]
            row=samples[flavour+"/table3"]
            means=np.array([row["higgs_fb"][0],row["zz_fb"][0],row["dy_fb"][0]+row["ttbar_fb"][0]])
            v=row["source_variance_fb2"]
            totals+=exposure*means
            variance+=exposure**2*np.array([v["higgs"][0],v["zz"][0],v["dy"][0]+v["ttbar"][0]])
            observed+=row["data"][0]
            expected_edu+=means.sum()*source["education_data_lumi_fb_inv"][energy]
            shape=samples[flavour+"/mass_shape"]
            signal=np.array(shape["higgs_fb"])*exposure
            bkg=sum(np.array(shape[k]) for k in ("zz_fb","dy_fb","ttbar_fb"))*exposure
            if np.any(bkg<=0): raise ValueError("Unsupported empty bin in public-spectrum likelihood")
            q+=significance(signal,bkg)**2
        rows[flavour]=dict(open_example_yield=totals.tolist(),mc_se=np.sqrt(variance).tolist(),
            cms_table3_yield=reference,ratio=(totals/reference).tolist(),
            data_at_open_exposure=observed,model_at_open_exposure=expected_edu)
    return dict(window=[110,160],columns=["Higgs","ZZ","DY plus ttbar compared with Z+X"],
                by_flavour=rows, approximate_known_background_asimov_4l_z_109_160=float(np.sqrt(q)))



def plot(out, target):
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 4.0), sharey=True, layout="constrained")
    for ax, (lo, hi) in zip(axes, WINDOWS):
        win = f"{lo}-{hi}"
        for ix, energy in enumerate((7,8,40)):
            if energy != 40:
                y = out["atlas_figure3"][f"{energy}/{win}"]["percent"][2]
                ax.plot(ix-.16, y, marker="o", color="black", label="ATLAS data" if ix == 0 else None)
                if lo == 100:
                    ax.errorbar(ix-.16, y, yerr=.5, color="black", capsize=2)
                kinematics = "atlas_kinematics"
            else:
                y = out["ssc_full_event_samples"][win]["percent"][2]
                ax.plot(ix-.16, y, marker="s", color="black", label="SSC shower simulation")
                kinematics = "ssc_kinematics"
            for dx, tag, color, desc in [(-.02,"outgoing_flavour","#236382","LO, jet flavour"),
                                          (.11,"all_quark_dijet","#ba542c","LO, all-quark dijets")]:
                r = out["hard_event_transfer"]["stages"][f"{energy}/{kinematics}/{tag}/{win}"]
                ax.errorbar(ix+dx,r["percent"][2], yerr=r["mc_se_percentage_points"][2],
                        fmt="D", ms=5, color=color, label=desc if ix==0 else None)
            if energy != 40:
                row=out["hard_event_transfer"]["stages"][f"{energy}/{kinematics}/calibrated_on_7TeV/{win}"]
                ax.plot(ix+.23,row["percent"][2],"^",color="#2d8247",label="LO, calibrated at 7 TeV" if ix==0 else None)
        ax.set_title(rf"${lo}<m_{{\gamma\gamma}}<{hi}$ GeV")
        ax.set_xticks([0,1,2],["7 TeV","8 TeV","40 TeV"])
        ax.grid(axis="y",alpha=.2)
        ax.set_xlim(-.45,2.45)
        ax.set_ylim(0,60)
    axes[0].set_ylabel("Dijet fraction of selected pairs [%]")
    h,l = axes[0].get_legend_handles_labels()
    fig.legend(h,l,ncol=3,loc="outside lower center",fontsize=8,frameon=False)
    fig.savefig(target,metadata={"CreationDate":None,"ModDate":None})
    plt.close(fig)


def plot_open_fourlepton(destination):
    src=json.loads((HERE/"cms-opendata.json").read_text())
    edges=np.array(src["edges_gev"]["mass_shape"])
    centers=(edges[1:]+edges[:-1])/2
    fig,axes=plt.subplots(1,3,figsize=(10,3.9),sharey=True,layout="constrained")
    for ax,flavour,title in zip(axes,("4e","4mu","2mu2e"),(r"$4e$",r"$4\mu$",r"$2e2\mu$")):
        data=np.zeros(len(centers))
        rates={k:np.zeros(len(centers)) for k in ("higgs_fb","zz_fb","dy_fb","ttbar_fb")}
        for energy,lumi in src["education_data_lumi_fb_inv"].items():
            row=src["rates_and_counts"][energy][flavour+"/mass_shape"]
            data+=row["data"]
            for k in rates: rates[k]+=lumi*np.array(row[k])
        reducible=rates["dy_fb"]+rates["ttbar_fb"]
        total=reducible+rates["zz_fb"]
        ax.stairs(reducible,edges,fill=True,color="#dea460",label=r"DY + $t\bar t$")
        ax.stairs(total,edges,baseline=reducible,fill=True,color="#79a9bb",label=r"$ZZ$")
        ax.stairs(total+rates["higgs_fb"],edges,color="#ad3436",lw=1.5,label="Signal + background")
        ax.plot(centers,data,"o",markersize=3.5,color="black",label="CMS Open Data")
        ax.set(xlabel=r"$m_{4\ell}$ [GeV]",title=title,xlim=(109,160),ylim=(0,None))
    axes[0].set_ylabel("Events / 3 GeV")
    handles,labels=axes[0].get_legend_handles_labels()
    fig.legend(handles,labels,loc="outside lower center",ncol=4,frameon=False,fontsize=8)
    fig.savefig(destination,metadata={"CreationDate":None,"ModDate":None})
    plt.close(fig)



def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output-dir",type=Path,default=HERE)
    args=p.parse_args()
    args.output_dir.mkdir(exist_ok=True,parents=True)
    files=[HERE/"atlas-fig3.csv", HERE/"cms-diphoton-categories.csv", HERE/"born-transfer.npz", SSC_POOL, HERE/"cms-opendata.json"]
    data=atlas_data()
    published4l={"4mu":[2.09,.30,1.12,.05,.13,.04,6], "mixed":[2.29,.33,.80,.05,1.27,.19,5],
                 "4e":[.90,.14,.44,.04,1.09,.20,2]}
    result=dict(sources=dict(atlas_figure3=ATLAS_NOTE, atlas_run1=PAPER, cms_run1=CMS, atlas_design=CSC,
            cms_tdr="https://doi.org/10.1088/0954-3899/34/6/S01"),
        input_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files},
        composition_column_order=CATEGORIES, atlas_figure3=data, ssc_full_event_samples=ssc_composition(),
        hard_event_transfer=transfer(files[2],data), atlas_14tev_design=design_lhc(),
        cms_7plus8tev_diphoton_from_table2=cms_categories(), cms_open_run1_fourlepton=cms_open_comparison(),
        cms_published_local_expected_125p5=dict(diphoton=2.8,fourlepton=3.8,combined=4.7),
        atlas_run1_fourlepton_120_130=dict(columns=["S","S_error","ZZ","ZZ_error","Zjets_tt","Zjets_tt_error","data"],
                    by_flavour=published4l), cms_tdr_14tev_m120=dict(optimized_diphoton_lumi_for_5sigma_fb_inv=7.7))
    zg=result["cms_7plus8tev_diphoton_from_table2"]["sigma_eff_gev"]["7plus8"]["categorized_z"]
    zl=result["cms_open_run1_fourlepton"]["approximate_known_background_asimov_4l_z_109_160"]
    result["cms_7plus8tev_two_channel_approximation"] = {
        "m_h_gev":125, "diphoton_z":zg, "fourlepton_z":zl, "combined_z":float(np.hypot(zg,zl)),
        "ratio_to_cms_125p5_expected":float(np.hypot(zg,zl)/4.7)}
    (args.output_dir/"results.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    plot(result,args.output_dir/"jet-fakes.pdf")
    plot_open_fourlepton(args.output_dir/"fourlepton-open.pdf")


if __name__ == "__main__":
    main()
