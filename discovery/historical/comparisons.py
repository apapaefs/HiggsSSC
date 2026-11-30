"""Collect published benchmarks, recalculated values and their uncertainties in one table."""
import argparse
import csv
import json
import math
from pathlib import Path


GEM = "https://lss.fnal.gov/archive/other/ssc/ssc-gem-tn-93-373.pdf"
SDC = "https://lss.fnal.gov/archive/design/fermilab-design-1992-03.pdf"
CMS = "https://cms-results.web.cern.ch/cms-results/public-results/publications/HIG-12-028/"
CMS_ERRORS = {
    "4e": ((.22,.22),(.3,.3),(.8,1.1)),
    "4mu": ((.32,.32),(.6,.6),(.6,.7)),
    "2mu2e": ((.44,.44),(.8,.8),(1.4,1.8)),
}


def table(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def collect(root):
    results = []
    def add(experiment, energy, mass, measurement, unit, reference, value, cut, source,
            ref_down="", ref_up="", error_down="", error_up=""):
        ratio = float(value)/float(reference) if value not in (None,"") and reference not in (None,"") and float(reference) else ""
        results.append(dict(experiment=experiment,energy_tev=energy,mass_or_window_gev=mass,
                            measurement=measurement,unit=unit,reference=reference,
                            reference_error_down=ref_down,reference_error_up=ref_up,value=value,
                            value_error_down=error_down,value_error_up=error_up,ratio=ratio,
                            cuts_and_comparison=cut,reference_url=source))
    for row in table(root/"gem/comparison.csv"):
        se = row["mc_se"]
        add("GEM",40,row["mass_gev"],row["observable"],row["unit"],row["reference"],row["calculated"],
            row["method"]+", two photons above 20 GeV in the GEM fiducial region",GEM,error_down=se,error_up=se)
    historical_z={}
    for r in table(root/"gem/historical-counting.csv"):
        if r["gem_reference_z"]:
            historical_z[r["mass_gev"]]=float(r["gem_reference_z"])
            add("GEM",40,r["mass_gev"],"Diphoton fixed-mass counting significance","sigma",
                r["gem_reference_z"],r["z_at_10_fb_inv"],"Table 18 mass window, 10 fb^-1",GEM)
    for r in table(root/"gem/matched-reach.csv"):
        if r["scenario"]=="MC signal and direct background":
            lumi=float(r["known_mass_L5_fb_inv"])
            z=5*math.sqrt(10/lumi)
            error=.5*z*float(r["mc_se_fb_inv"])/lumi
            add("GEM",40,r["mass_gev"],"Reconstructed diphoton fixed-mass counting significance","sigma",
                historical_z[r["mass_gev"]],z,"Native vintage signal and direct continuum with GEM jet fakes, Table 18 window, 10 fb^-1",
                GEM,error_down=error,error_up=error)
    four_table = table(root/"fourlepton/benchmarks.csv")
    for row in four_table:
        se = row["mc_se"]
        add(row["experiment"],40,row["mass_gev"],row["quantity"],"",row["reference"],row["calculated"],
            row["model"],GEM if row["experiment"]=="GEM" else SDC,error_down=se,error_up=se)
    lhc = json.loads((root/"lhc/results.json").read_text())
    for key, row in lhc["atlas_14tev_design"].items():
        channel, mass = key.split("/")
        value = row["reconstructed_z"] if channel=="diphoton" else row["known_background_asimov_z"]
        add("ATLAS design",14,mass,channel+" counting significance","sigma",row["published_counting_z"],
            value, f"{row['luminosity_fb_inv']} fb^-1, from published selected cross sections",
            lhc["sources"]["atlas_design"])
    design=json.loads((root/"lhc/atlas14/acceptance.json").read_text())
    for r in design["derived"]:
        cut=("120 GeV efficiency calibration" if r["mass"]==120 else "Held-out mass with 120 GeV efficiency calibration")
        for k in ("selection_efficiency","mass_window_efficiency"):
            add("ATLAS design",14,r["mass"],k,"fraction",r["published_"+k],r[k],cut,
                lhc["sources"]["atlas_design"],error_down=r[k+"_mc_se"],error_up=r[k+"_mc_se"])
        add("ATLAS design",14,r["mass"],"Diphoton core width","GeV",r["published_width_gev"],
            r["fixed_fractional_width_gev"],"Fixed fractional resolution anchored at 120 GeV",
            lhc["sources"]["atlas_design"])
    leptons=json.loads((root/"lhc/atlas14/fourlepton.json").read_text())
    def signal_rate_error(predicted, sample):
        # The three final states are exclusive multinomial cells in one run.
        total=sum(row[0] for row in sample["counts"])
        return (sum(s*s*total/row[-1] for s,row in zip(predicted,sample["counts"])) -
                sum(predicted)**2)/total
    anchor=next(s for s in leptons["samples"] if s["mass"]==130)
    for r,sample in zip(leptons["result"],leptons["samples"]):
        m=r["mass"]
        note="ATLAS generator filter, four leptons above 5 GeV with absolute eta below 2.7"
        add("ATLAS design",14,m,"Four-lepton generator filter","fraction",r["published_filter"],
            r["filter_efficiency"],note,lhc["sources"]["atlas_design"],
            error_down=r["filter_mc_se"],error_up=r["filter_mc_se"])
        note=("130 GeV flavour-efficiency calibration" if m==130 else
              "Held-out mass with 130 GeV flavour-efficiency calibration")
        expected=r["expected_selected_fb"]
        for i,flavour in enumerate(leptons["flavours"]):
            se=r["selected_mc_se_fb"][i]
            add("ATLAS design",14,m,flavour+" selected signal rate","fb",r["published_selected_fb"][i],
                expected[i],note,lhc["sources"]["atlas_design"],error_down=se,error_up=se)
        se=0. if m==130 else math.sqrt(signal_rate_error(expected,sample)+signal_rate_error(expected,anchor))
        add("ATLAS design",14,m,"Total selected four-lepton signal rate","fb",sum(r["published_selected_fb"]),
            sum(expected),note,lhc["sources"]["atlas_design"],error_down=se,error_up=se)
    cones=json.loads((root/"diphoton/diphox/comparison.json").read_text())
    c=cones["atlas14_120"]
    anchor=next(r for r in design["derived"] if r["mass"]==120)
    transfer_mc=c["predicted_fb"]*anchor["generated_fiducial_acceptance_mc_se"]/anchor["generated_fiducial_acceptance"]
    integration=1000*c["integration_error_sum_pb"]*c["signal_to_prompt_detector_transfer"]
    combined_error=math.hypot(integration,transfer_mc)
    add("ATLAS design",14,120,"Prompt continuum in design mass window","fb",c["atlas_expected_fb"],c["predicted_fb"],
        "DIPHOX direct plus one- and two-fragmentation components times signal-calibrated photon response, integration and transfer MC errors",
        lhc["sources"]["atlas_design"],error_down=combined_error,error_up=combined_error)
    cms_design=json.loads((root/"lhc/cms-design.json").read_text())
    peak=cms_design["windows"][0]
    for label,reference,value,unit in [
        ("Signal in a 2 GeV window at 20 fb^-1",350,peak["signal_events_20_fb_inv"],"events"),
        ("Background in a 2 GeV window at 20 fb^-1",7000,peak["background_events_20_fb_inv"],"events"),
        ("Fixed-mass discovery, known background",27.4,cms_design["best_tabulated_known_fb_inv"],"fb^-1"),
        ("Fixed-mass discovery, fitted background",48.7,cms_design["best_tabulated_profiled_fb_inv"],"fb^-1")]:
        add("CMS design",14,120,label,unit,reference,value,
            "Tables 2.1, 2.4, 2.5 and 2.7, tabulated cuts and window efficiencies, approximate Asimov counting inference",
            cms_design["source"])
    for energy, published in ((7,1.8),(8,2.6)):
        value = lhc["atlas_figure3"][f"{energy}/100-160"]["percent"][2]
        add("ATLAS Run 1",energy,"100-160","Dijet fraction","percent",published,value,
            "Inclusive tight photons, integrated digitization of ATLAS-CONF-2012-091 Figure 3",
            lhc["sources"]["atlas_figure3"],.5,.5)
    atlas4=json.loads((root/"lhc/atlas-run1-fourlepton.json").read_text())
    for flavour,r in atlas4["window_results"].items():
        ref=lhc["atlas_run1_fourlepton_120_130"]["by_flavour"][flavour]
        se=math.hypot(r["zz_mc_se"],r["zz_from_atlas_signal_normalization_se"])
        add("ATLAS Run 1","7+8","120-130",flavour+" selected ZZ background","events",
            r["atlas_zz_events"],r["zz_events"],"CMS open-data ZZ to H ratio times ATLAS selected signal",
            lhc["sources"]["atlas_run1"],ref[3],ref[3],se,se)
        add("ATLAS Run 1","7+8","120-130",flavour+" reducible background","events",r["atlas_reducible_events"],
            r["reducible_events"],"ATLAS all-mass reducible yield times mass fraction calibrated in 4mu; published covariance unavailable",
            lhc["sources"]["atlas_run1"],ref[5],ref[5])
    for flavour, row in lhc["cms_open_run1_fourlepton"]["by_flavour"].items():
        for i,(label,ref,ours,se) in enumerate(zip(lhc["cms_open_run1_fourlepton"]["columns"],
                row["cms_table3_yield"],row["open_example_yield"],row["mc_se"])):
            lo,hi=CMS_ERRORS[flavour][i]
            add("CMS Run 1","7+8","110-160",flavour+" "+label,"events",ref,ours,
                "CMS open-data selection and separate 7 and 8 TeV exposures, compared with Table 3",
                CMS+"CMS-HIG-12-028_Table_003.pdf",lo,hi,se,se)
    for channel,ref in lhc["cms_published_local_expected_125p5"].items():
        ours=lhc["cms_7plus8tev_two_channel_approximation"][channel+"_z"]
        add("CMS Run 1","7+8","125.5 reference, 125 model",channel+" expected local significance",
            "sigma",ref,ours,"Discovery exposures by energy, public category inputs and open-data spectra",
            CMS+"CMS-HIG-12-028_Table_006.pdf")
    for row in table(root/"gem/atlas13/spectrum.csv"):
        if float(row["low_gev"])<125<=float(row["high_gev"]):
            for model in ("diphox","nnlojet_nnlo","sherpa"):
                add("ATLAS isolated photons",13,f'{row["low_gev"]}-{row["high_gev"]}',model+" prompt density",
                    "pb/GeV",row["data"],row[model],"ATLAS isolated-photon fiducial definition, HEPData yy_m",
                    "https://www.hepdata.net/record/ins1887997",row["data_down"],row["data_up"],
                    row[model+"_down"],row[model+"_up"])
    return results


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,default=Path(__file__).resolve().parent)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    rows=collect(args.input)
    with args.output.open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
