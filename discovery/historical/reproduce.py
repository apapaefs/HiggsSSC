"""Rebuild the historical SSC benchmark tables, mass spectra and discovery figures offline."""
import argparse
import csv
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
MANIFEST = HERE / "input-files.sha256"
PHOTONS = HERE / "diphoton"
FOUR = HERE / "fourlepton"
CONTROL = HERE / "fourlepton_controls"
REACH = HERE / "reach"
STUDIES={"prefix-200k":("simulated_prefix",[]),
         "full-qq-five-prompt":("simulated_full_qq",["--full-quarks"]),
         "full-qq-weighted-ew":("simulated_ew_weighted",["--weighted-ew"])}


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024*1024), b""):
            h.update(chunk)
    return h.hexdigest()


def input_set():
    external = [
        "discovery/data/gem-table18.csv",
        "discovery/gem_signal/inputs/mode_rates.json",
        "discovery/mass_scan/gem_range/projection/pooled.npz",
        "discovery/mass_scan/gem_range/lepton_tag/background_mc/zee_audit/selection/noise.py",
    ]
    material = {".csv", ".json", ".npz", ".gz", ".tgz", ".dat"}
    inputs={REPO/name for name in external}
    inputs.update(p for p in HERE.rglob("*") if p.is_file() and p.suffix in material)
    for line in (REACH/"inputs.sha256").read_text().splitlines():
        source=(HERE/line.split("  ",1)[1]).resolve()
        if not source.is_relative_to(REPO):
            raise ValueError("Likelihood input outside the checkout")
        inputs.add(source)
    return sorted(inputs)


def check_manifest():
    seen = set()
    for line in MANIFEST.read_text().splitlines():
        expected, name = line.split("  ", 1)
        source = REPO / name
        if source in seen or not source.is_relative_to(REPO) or not source.is_file():
            raise ValueError(f"Duplicate or missing release input {name}")
        if digest(source) != expected:
            raise ValueError(f"SHA-256 mismatch for {name}")
        seen.add(source)
    if not seen:
        raise ValueError("Empty release manifest")
    if seen!=set(input_set()):
        raise ValueError("Release manifest omits a new input or includes a file outside the release")
    return len(seen)


def compare(a, b, where):
    """Allow harmless BLAS and nonlinear-fit round-off across supported environments."""
    if isinstance(a, dict):
        if set(a) != set(b):
            raise ValueError(f"Keys differ at {where}")
        for key in a:
            compare(a[key], b[key], f"{where}/{key}")
    elif isinstance(a, list):
        if where.endswith(("/rates_fb","/source_covariance_fb2")) and all(
            isinstance(row,list) and len(row) in (2,3) for values in (a,b) for row in values
        ):
            # An omitted sparse cell and an explicitly stored exact zero are identical.
            a=[row for row in a if row[-1]!=0]
            b=[row for row in b if row[-1]!=0]
        if len(a) != len(b):
            raise ValueError(f"Array lengths differ at {where}")
        for i, (x, y) in enumerate(zip(a,b)):
            compare(x, y, f"{where}[{i}]")
    elif isinstance(a, (int,float)) and not isinstance(a,bool):
        if not np.isclose(a, b, rtol=2e-6, atol=1e-8, equal_nan=True):
            raise ValueError(f"Numeric difference at {where}: {a} vs {b}")
    elif a != b:
        raise ValueError(f"Value differs at {where}")


def check_outputs(target, copied):
    checked = []
    for path in sorted(target.rglob("*")):
        rel = path.relative_to(target)
        reference = HERE / rel
        if not path.is_file() or not reference.is_file() or str(rel) in copied:
            continue
        if path.suffix == ".json":
            compare(json.loads(reference.read_text()), json.loads(path.read_text()), str(rel))
        elif path.suffix == ".csv":
            with reference.open() as a, path.open() as b:
                ar, br = list(csv.reader(a)), list(csv.reader(b))
            if len(ar) != len(br) or ar[0] != br[0]:
                raise ValueError(f"Inconsistent table shape or header in {rel}")
            for i,(old,new) in enumerate(zip(ar[1:],br[1:])):
                if len(old)!=len(new):
                    raise ValueError(f"Inconsistent column count at {rel}:{i+2}")
                for x,y in zip(old,new):
                    if x==y:
                        continue
                    try:
                        compare(float(x),float(y),f"{rel}:{i+2}")
                    except ValueError as exc:
                        raise ValueError(f"Table entry differs at {rel}:{i+2}: {x} vs {y}") from exc
        elif path.suffix == ".npz":
            with np.load(reference,allow_pickle=False) as a, np.load(path,allow_pickle=False) as b:
                if set(a.files)!=set(b.files):
                    raise ValueError(f"Variable names differ in {rel}")
                for key in a:
                    if np.issubdtype(a[key].dtype,np.number):
                        np.testing.assert_allclose(a[key],b[key],rtol=2e-6,atol=1e-8,err_msg=f"{rel}/{key}")
                    else:
                        np.testing.assert_array_equal(a[key],b[key],err_msg=f"{rel}/{key}")
        elif path.suffix == ".tex" or (path.name=="README.md" and path.parent.name in STUDIES):
            if path.read_text()!=reference.read_text():
                raise ValueError(f"Generated report text differs in {rel}")
        else:
            continue
        checked.append(str(rel))
    return checked


def check_figures(target,scratch):
    """Check page count and, with Poppler available, the rendered figure against the release."""
    os.environ.setdefault("MPLCONFIGDIR",str(scratch/"mpl"))
    from matplotlib.image import imread
    poppler=shutil.which("pdftoppm")
    checks={}
    for figure in sorted(target.rglob("*.pdf")):
        relative=figure.relative_to(target)
        reference=HERE/relative
        if not reference.is_file():
            continue
        def pages(path):
            data=path.read_bytes()
            if not data.startswith(b"%PDF-") or not data.rstrip().endswith(b"%%EOF"):
                raise ValueError("Invalid PDF in "+str(relative))
            count=len(re.findall(rb"/Type\s*/Page\b",data))
            if count==0:
                raise ValueError("No pages found in "+str(relative))
            return count
        expected,observed=pages(reference),pages(figure)
        if expected!=observed:
            raise ValueError("Page count differs in "+str(relative))
        check={"pages":observed}
        if poppler:
            def render(path,page):
                image=scratch/"figure-check"
                subprocess.run([poppler,"-r","72","-f",str(page),"-l",str(page),"-singlefile",
                                "-png",str(path),str(image)],check=True,stderr=subprocess.DEVNULL)
                return imread(image.with_suffix(".png"))[:,:,:3]
            errors=[]
            for page in range(1,expected+1):
                a,b=render(reference,page),render(figure,page)
                if a.shape!=b.shape:
                    raise ValueError("Rendering dimensions differ in "+str(relative))
                errors.append(float(np.abs(a-b).mean()))
            check["max_page_mean_absolute_rgb_difference"]=max(errors)
            if max(errors)>.025:
                raise ValueError("Rendered image differs in "+str(relative))
        checks[str(relative)]=check
    return checks


def extract_packets(source, directory):
    # Release packets contain regular CSV and JSON files only.
    with tarfile.open(source,"r:gz") as archive:
        for member in archive:
            name = Path(member.name)
            if name.is_absolute() or ".." in name.parts or not member.isfile():
                raise ValueError(f"Unexpected rare-background packet {name}")
            with archive.extractfile(member) as src:
                path = directory / name
                path.parent.mkdir(parents=True,exist_ok=True)
                with path.open("wb") as dest:
                    shutil.copyfileobj(src,dest)


def study_reports(folder,output,environment,scenario):
    weighted=scenario=="simulated_ew_weighted"
    env=dict(environment,SSC_AUDITED_PREFIX="1" if scenario=="simulated_prefix" else "0",
             SSC_FIVE_PROMPT="0" if weighted else "1",SSC_WEIGHTED_EW="1" if weighted else "0")
    def run(script,*args):
        subprocess.run([sys.executable,str(REACH/script),*map(str,args)],env=env,check=True)
    run("summary.py","--scenario",scenario,"--results",folder,"--output",output)
    run("report.py","--results",folder,"--output",output)
    if (folder/"simultaneous.json").is_file():
        run("uncertainty_plot.py","--scenario",scenario,"--joint",folder/"simultaneous.json",
            "--power-table",output/"sideband-discovery-power.csv","--output",output/"uncertainty-power.pdf")
    if scenario!="simulated_prefix":
        run("release_note.py","--results",folder,"--scenario",scenario,"--output",output/"README.md")


def reproduce(target, scratch, require_complete):
    done = []
    pending = []
    copied = []
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               VECLIB_MAXIMUM_THREADS="1", OMP_NUM_THREADS="1",
               MPLCONFIGDIR=str(scratch/"mpl"), MPLBACKEND="Agg")
    def run(script, *args):
        subprocess.run([sys.executable,str(HERE/script),*map(str,args)],env=env,check=True)
    def publish_input(source, relative):
        shutil.copyfile(source,target/relative)
        copied.append(relative)
    def completed(name):
        print(name, flush=True)
        done.append(name)
    gamma = target/"diphoton"
    gamma.mkdir(parents=True)
    for script, flag, subdir in [
        ("gem/benchmark.py","--output","gem"),
        ("gem/atlas13/compare.py","--output","gem/atlas13"),
        ("lhc/benchmarks.py","--output-dir","lhc"),
        ("fourlepton/report.py","--output","fourlepton"),
    ]:
        run(script,flag,target/subdir)
        completed(subdir+" comparison")
    atlas14=target/"lhc/atlas14"
    atlas14.mkdir(parents=True)
    run("lhc/atlas14/acceptance.py","--replay",HERE/"lhc/atlas14/acceptance.json","--output",atlas14/"acceptance.json")
    completed("ATLAS design photon efficiencies at held-out masses")
    run("lhc/atlas14/fourlepton.py","--replay",HERE/"lhc/atlas14/fourlepton.json","--output",atlas14/"fourlepton.json")
    completed("ATLAS design four-lepton filter and selected rates by flavour")
    run("lhc/atlas_run1_4l.py","--output",target/"lhc/atlas-run1-fourlepton.json")
    completed("Run 1 ATLAS four-lepton background flavour transfers")
    run("lhc/cms_design.py","--output",target/"lhc/cms-design.json")
    completed("CMS design diphoton counting-window reach and sideband uncertainty")
    diphox=gamma/"diphox"
    diphox.mkdir()
    run("diphoton/diphox/compare.py","--output",diphox/"comparison.json")
    completed("Matched fixed-cone photon integrations at 40 and 14 TeV")
    run("comparisons.py","--input",target,"--output",target/"benchmark-comparison.csv")
    completed("Comparison table with reference uncertainties, ratios, cuts and sources")
    run("diphoton/signal_rates.py",PHOTONS/"signal-events.npz", gamma)
    run("cutflows.py","--input",target,"--output",target/"signal-cutflows.csv")
    if (PHOTONS/"mass-templates.json").is_file():
        run("diphoton/mass_templates.py","--input",PHOTONS/"mass-templates.json","--output",gamma/"mass-templates.json")
        run("plots.py","mass-response","--input",gamma,"--output",gamma)
        completed("Independent modern gluon-fusion photon mass templates and widths across the scan")
    run("plots.py","observables","--input",gamma,"--output",gamma)
    completed("Seven-mode photon cutflow, signal spectra and selected observables")
    bbh = PHOTONS/"bbh/events.npz"
    if bbh.is_file():
        (gamma/"bbh").mkdir()
        run("diphoton/bbh/acceptance.py","--replay","--packets",bbh,"--output",gamma/"bbh/acceptance.json")
        completed("Bottom-fusion acceptance and resolved bottom-quark recoil")
    packet_dir = scratch/"rare"
    extract_packets(PHOTONS/"rare-packets.tgz",packet_dir)
    run("diphoton/rare_summary.py",packet_dir,gamma)
    completed("Rare-photon spectra and source-event covariance")
    controls = json.loads((CONTROL/"spectra.json").read_text())
    prefix_packet=FOUR/"prefix200k-candidates.npz"
    if prefix_packet.is_file():
        run("fourlepton/packets.py","replay",prefix_packet,target/"fourlepton/archive-prefix200k.json")
        completed("Historical four-lepton candidate rates and source covariance for the audited 200k quark subsamples")
    if (FOUR/"candidates.npz").is_file():
        run("fourlepton/packets.py","replay",FOUR/"candidates.npz",target/"fourlepton/archive-spectra.json")
        completed("Full four-lepton source-event projection and covariance")
    rows = controls["prompt_samples"] + controls["control_samples"]
    raw_controls = scratch/"rare-fourlepton.json"
    raw_controls.write_text(json.dumps(rows))
    out_control=target/"fourlepton_controls/spectra.json"
    out_control.parent.mkdir()
    flags=["--partial"] if controls["pending_samples"] else []
    run("fourlepton_controls/package.py",raw_controls,"--output",out_control,*flags)
    completed("Rare four-lepton and loose-lepton control yields")
    if (target/"fourlepton/archive-spectra.json").is_file():
        run("plots.py","fourlepton-full-five","--input",target/"fourlepton","--output",target/"fourlepton")
        if (FOUR/"observables.json").is_file():
            run("plots.py","fourlepton-full-five-observables","--output",target/"fourlepton")
        completed("Full quark sample with five rare prompt processes, selected variables and mass spectrum")
    weighted_spectrum=(CONTROL/"spectra-importance.json").is_file()
    weighted_observables=(FOUR/"observables-importance.json").is_file()
    if weighted_spectrum:
        if (CONTROL/"importance-candidates.npz").is_file():
            run("fourlepton_controls/importance_packet.py","replay",CONTROL/"importance-candidates.npz",
                out_control,FOUR/"observables.json",out_control.with_name("spectra-importance.json"),
                target/"fourlepton/observables-importance.json")
            completed("Event-level weighted electroweak projection in mass, subleading Z mass and softest-lepton momentum")
            for name in ("ew-proposal-check.json","ew-truth-check.json","ew-gauge-check.json"):
                publish_input(CONTROL/name,"fourlepton_controls/"+name)
            proposal=json.loads((out_control.parent/"ew-proposal-check.json").read_text())
            truth=json.loads((out_control.parent/"ew-truth-check.json").read_text())
            data=json.loads(out_control.with_name("spectra-importance.json").read_text())
            checks=[r["loose_fixed_order_check_116_134"] for r in data["prompt_samples"] if r["generation"]["name"].startswith("ew4ljj_")]
            np.testing.assert_allclose([sum(r["selected_fb"] for r in checks),np.linalg.norm([r["source_mc_se_fb"] for r in checks])],
                                       [truth["importance_sum_fb"],truth["importance_source_mc_se_fb"]],rtol=2e-12)
            with np.load(CONTROL/"importance-candidates.npz",allow_pickle=False) as packet:
                meta=json.loads(str(packet["metadata"]))
                hard=packet["hard"]
                signed={(meta[r["case"]]["case"],int(r["source"])):float(r["rate_fb"]) for r in hard[hard["rate_fb"]<0]}
            reference={(r["detector_case"],r["original_source"]):r["native_reweighted_fb"] for r in proposal["negative_target_sources"]}
            if set(signed)!=set(reference):
                raise ValueError("Signed electroweak hard source IDs differ from the proposal check")
            np.testing.assert_allclose([signed[k] for k in reference],list(reference.values()),rtol=2e-12)
            completed("Verified negative source weights and the independently recorded 116–134 GeV electroweak truth yield")
            gauge=json.loads((out_control.parent/"ew-gauge-check.json").read_text())
            sources={"packet":"importance-candidates.npz","spectra":"spectra-importance.json","matrix_evaluator":"ew_matrix.py"}
            if gauge["input_sha256"]!={name:digest(CONTROL/file) for name,file in sources.items()}:
                raise ValueError("Gauge comparison uses different electroweak simulation inputs")
            if sum(r["selected_sources"] for r in gauge["proposals"])!=gauge["selected_sources"]:
                raise ValueError("Gauge comparison has an inconsistent source count")
            replay=json.loads(out_control.with_name("spectra-importance.json").read_text())
            for window,thresholds in replay["both_hard_jets_pt_thresholds_gev"]["all_ew"].items():
                row=gauge["windows"][window]
                np.testing.assert_allclose(row["unitary_fb"],thresholds["10"]["selected_fb"],rtol=2e-12,atol=0.)
                np.testing.assert_allclose(row["fractional_change"],row["feynman_fb"]/row["unitary_fb"]-1,atol=1e-14)
            completed("Checked the electroweak gauge comparison against the reconstructed mass windows")
        else:
            publish_input(CONTROL/"spectra-importance.json","fourlepton_controls/spectra-importance.json")
            if weighted_observables:
                publish_input(FOUR/"observables-importance.json","fourlepton/observables-importance.json")
        run("plots.py","fourlepton-weighted-ew","--input",target/"fourlepton","--output",target/"fourlepton")
        completed("Eight-prompt four-lepton mass spectrum with matrix-element-weighted electroweak showers")
        if weighted_observables:
            run("plots.py","fourlepton-weighted-ew-observables","--input",target/"fourlepton","--output",target/"fourlepton")
            completed("Selected four-lepton observables with matrix-element-weighted electroweak showers")
    if (FOUR/"hf-sidebands.json").is_file():
        run("control_tables.py","--controls",out_control,"--output",out_control.parent)
        completed("Loose-to-tight real-lepton control counts and instrumental probe coefficients by flavour")
    if prefix_packet.is_file():
        run("plots.py","fourlepton-prefix","--input",target/"fourlepton","--output",target/"fourlepton")
        completed("Audited quark-continuum prefix mass spectrum with available prompt backgrounds")
        run("pilot.py","--split",prefix_packet,"--output",target/"fourlepton")
        completed("Independent quark-continuum mass-shape check in two disjoint halves of the prefix")
        if (target/"fourlepton/archive-spectra.json").is_file():
            run("pilot.py","--prefix",target/"fourlepton/archive-prefix200k.json",
                "--full",target/"fourlepton/archive-spectra.json","--output",target/"fourlepton")
            completed("Disjoint quark-continuum shape and normalization check across the four-lepton scan")
    if (FOUR/"observables-prefix200k.json").is_file():
        run("plots.py","fourlepton-prefix-observables","--output",target/"fourlepton")
        completed("Selected four-lepton observables with the audited quark subsamples")
    if (CONTROL/"fake-candidates.npz").is_file():
        run("fourlepton_controls/fake_spectra.py","replay",CONTROL/"fake-candidates.npz",out_control.with_name("fake-shapes.json"))
        run("plots.py","fake-controls","--input",out_control.parent,"--output",out_control.parent)
        completed("Conditional jet-to-electron mass spectra under independent and correlated fake hypotheses")
    tracker_windows=REACH/"prefix-200k/instrumental-sweep.json"
    if tracker_windows.is_file() and (CONTROL/"tracker.json").is_file():
        run("fourlepton_controls/tracker.py","--windows",tracker_windows,"--output",out_control.with_name("tracker.json"))
        completed("GEM tracker and SDC/UA1 lepton-transfer working points in the 125 GeV windows")
    transfer=PHOTONS/"isolation-events.npz"
    if transfer.is_file():
        run("diphoton/isolation.py",transfer,gamma/"isolation-transfer.json")
        completed("Paired calorimeter-isolation transfers for prompt and photon–jet events")
    if all((PHOTONS/name).is_file() for name in ("isolation-events.npz","continuum.npz","box.npz")):
        # Use recomputed signal, rare spectra and isolation alongside the immutable full-MC inputs.
        for name in ("continuum.npz","box.npz","dijet.npz","flavour-transfer.json"):
            shutil.copyfile(PHOTONS/name,gamma/name)
        run("diphoton/background.py","--input",gamma,"--output",gamma)
        run("diphoton/sidebands.py","--input",gamma,"--output",gamma)
        run("diphoton/working_point_fit.py","--input",gamma,"--output",gamma)
        run("plots.py","diphoton","--input",gamma,"--output",gamma)
        run("plots.py","sideband","--input",gamma,"--output",gamma)
        if all((PHOTONS/("angular-"+kind+".npz")).is_file() for kind in ("nlo","dijet","box")):
            run("diphoton/angular.py","--input",gamma,"--rare-packets",packet_dir,"--output",gamma)
            completed("Selected diphoton Collins–Soper angle with all ten backgrounds and seven signal modes")
        else:
            pending.append("Inclusive angular distribution awaits the full NLO, dijet and box angular projections")
        for name in ("continuum.npz","box.npz","dijet.npz","flavour-transfer.json"):
            (gamma/name).unlink()
        completed("Inclusive photon mass spectrum and held-out sideband fits")
    else:
        pending.append("Photon continuum mass spectrum and held-out sideband fits need continuum.npz, box.npz and isolation-events.npz")
    if (FOUR/"archive-spectra.json").is_file() and not controls["pending_samples"]:
        if not (target/"fourlepton/archive-spectra.json").is_file():
            publish_input(FOUR/"archive-spectra.json","fourlepton/archive-spectra.json")
        run("plots.py","fourlepton","--input",target/"fourlepton","--output",target/"fourlepton")
        completed("Four-lepton mass spectra by flavour with all generated prompt classes")
    else:
        required=list(controls["pending_samples"])
        if not (FOUR/"archive-spectra.json").is_file():
            required.append("nominal four-lepton archive")
        if not weighted_spectrum:
            pending.append("Four-lepton mass spectra await "+", ".join(required))
    if (FOUR/"observables.json").is_file() and not controls["pending_samples"]:
        run("plots.py","fourlepton-observables","--output",target/"fourlepton")
        completed("Four-lepton softest-lepton momentum and subleading Z mass")
    else:
        if not weighted_observables:
            pending.append("Historical four-lepton selected observables await the complete prompt projection")
    # These per-window control summaries originate in the event archive.
    for name in ("hf.json","isolation.json","sdc-hf.json","hf-sidebands.json"):
        if (FOUR/name).is_file():
            publish_input(FOUR/name,"fourlepton/"+name)
    if (PHOTONS/"zee.json").is_file():
        publish_input(PHOTONS/"zee.json","diphoton/zee.json")
    reach_output=target/"reach"
    reach_output.mkdir()
    for path in sorted(REACH.glob("*.json")):
        if path.name=="discovery-summary.json":
            continue
        publish_input(path,"reach/"+path.name)
    run("reach/verify.py")
    verified_studies=set()
    for study,(scenario,verification_flags) in STUDIES.items():
        prefix=REACH/study
        pilot_combined=prefix/(scenario+"-combined-sideband-scan.json")
        if not pilot_combined.is_file():
            continue
        stage=reach_output/study
        stage.mkdir()
        for path in sorted(prefix.glob("*.json")):
            if path.name!="discovery-summary.json":
                publish_input(path,"reach/"+study+"/"+path.name)
        for path in sorted(prefix.glob("*-coherent-shapes.csv")):
            publish_input(path,"reach/"+study+"/"+path.name)
        if (stage/"tracker-power.json").is_file():
            power=json.loads((stage/"tracker-power.json").read_text())
            tracker=json.loads(out_control.with_name("tracker.json").read_text())
            hypotheses={(k,h["shared_fraction"],p):h["sum_of_larger_rate_plus_mc_se_fb"]
                        for k,v in tracker["results"].items() for h in v["models"] for p in (.5,.9)}
            if power["scenario"]!=scenario or power["null_mass_trials"]!=161 or len(power["rows"])!=len(hypotheses):
                raise ValueError("Inconsistent tracker-power mass range or hypothesis count")
            for r in power["rows"]:
                key=(r["working_point"],r["shared_fraction"],r["power"])
                cap=hypotheses.pop(key)
                preferred=min(v for v in (r["joint_sufficient_fb_inv"],r["photon_sufficient_fb_inv"]) if v is not None)
                np.testing.assert_allclose([r["cap_fb"],r["preferred_sufficient_fb_inv"],r["design_months"]],
                                           [cap,preferred,1.2*preferred])
            completed("Verified tracker caps, discovery-power targets and design months across the 161 mass trials")
        run("manuscript_table.py","--input",stage,"--output",stage,"--study",scenario)
        run("calendar_plot.py","--record",stage/pilot_combined.name,"--output",stage)
        completed("Projected discovery calendar for "+study)
        seminar_record="scheduled-looks-ew.json" if scenario=="simulated_ew_weighted" else "scheduled-looks.json"
        if (stage/seminar_record).is_file():
            run("calendar_plot.py","--looks",stage/seminar_record,"--output",stage)
            completed("Repeated-seminar probability with the joint mass and calendar trials correction")
        if (prefix/"discovery-summary.csv").is_file():
            run("reach/prefix_replay.py",*verification_flags,"--verify")
            study_reports(stage,stage,env,scenario)
            verified_studies.add(scenario)
            completed("Verified significance, mass-dependent probabilities and discovery power for "+study)
    coherent=REACH/"simulated-diphoton-coherent-shapes.csv"
    if coherent.is_file():
        publish_input(coherent,"reach/"+coherent.name)
        run("reach/plot_transfer.py","--table",reach_output/coherent.name,"--output",reach_output/"sideband-closure.pdf")
        completed("Held-out bias and photon shape variation over the discovery scan")
    for scenario in ("gem","simulated"):
        necessary=[REACH/f"{scenario}-{ch}.json" for ch in ("diphoton","fourlepton","combined")]
        if all(path.is_file() for path in necessary):
            out=reach_output if scenario=="gem" else reach_output/"simulated-figures"
            run("reach/summary.py","--scenario",scenario,"--output",out)
            completed(scenario+" reach and discovery-probability curves")
        elif scenario!="simulated" or "simulated_ew_weighted" not in verified_studies:
            pending.append(scenario+" per-channel discovery calibration")
    run("reach/report.py","--results",reach_output,"--output",reach_output)
    if "simulated_ew_weighted" in verified_studies and not (reach_output/"simulated-combined-sideband-scan.json").is_file():
        run("manuscript_table.py","--input",reach_output/"full-qq-weighted-ew","--study","simulated_ew_weighted","--output",target)
    else:
        run("manuscript_table.py","--input",reach_output,"--output",target)
    completed("Historical reach LaTeX table, numerical exposures and announcement opportunities")
    combined=reach_output/"simulated-combined-sideband-scan.json"
    if combined.is_file():
        run("calendar_plot.py","--record",combined,"--output",target)
        completed("Projected running calendars and first seminar opportunities at 50% and 90% discovery probability")
    if (reach_output/"scheduled-looks.json").is_file():
        run("calendar_plot.py","--looks",reach_output/"scheduled-looks.json","--output",target)
    full_tables = [REACH/f"{scenario}-{ch}-sideband-scan.json"
                   for scenario in ("gem","simulated") for ch in ("diphoton","combined")]
    if not all(path.is_file() for path in full_tables) and "simulated_ew_weighted" not in verified_studies:
        pending.append("Mass-scan probabilities with fitted photon normalization await the remaining calibrations")
    if require_complete and pending:
        raise ValueError("Required release products unavailable: "+"; ".join(pending))
    return done,pending,copied


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=Path("results/historical"))
    parser.add_argument("--require-complete",action="store_true",help="Require both channels and all discovery calibrations")
    parser.add_argument("--refresh-inputs",action="store_true",help="Maintainer operation: hash the current release inputs")
    parser.add_argument("--refresh-prefix",action="store_true",help="Rebuild every calibrated prefix report and its checksums")
    parser.add_argument("--refresh-full-quarks",action="store_true",help="Rebuild the full-quark five-prompt reports and checksums")
    parser.add_argument("--refresh-weighted-ew",action="store_true",help="Rebuild the eight-prompt weighted electroweak reports and checksums")
    parser.add_argument("--refresh-reports",action="store_true",help="Rebuild all frozen search reports and benchmark comparisons before hashing")
    args=parser.parse_args()
    refresh=[s for s,flag in (("prefix-200k",args.refresh_prefix),("full-qq-five-prompt",args.refresh_full_quarks),
                              ("full-qq-weighted-ew",args.refresh_weighted_ew)) if flag]
    if args.refresh_reports:
        refresh=[s for s,(scenario,_) in STUDIES.items()
                 if (REACH/s/(scenario+"-combined-coherent-shapes.json")).is_file()]
    for study in refresh:
        scenario,flags=STUDIES[study]
        source=REACH/study
        with tempfile.TemporaryDirectory() as tmp:
            env=dict(os.environ,MPLCONFIGDIR=str(Path(tmp)/"mpl"),MPLBACKEND="Agg",OPENBLAS_NUM_THREADS="1",
                     MKL_NUM_THREADS="1",OMP_NUM_THREADS="1",VECLIB_MAXIMUM_THREADS="1")
            study_reports(source,source,env,scenario)
            subprocess.run([sys.executable,str(HERE/"manuscript_table.py"),"--input",str(source),
                            "--output",str(source),"--study",scenario],env=env,check=True)
            seminar_record="scheduled-looks-ew.json" if scenario=="simulated_ew_weighted" else "scheduled-looks.json"
            for flag,file in (("--record",scenario+"-combined-sideband-scan.json"),("--looks",seminar_record)):
                subprocess.run([sys.executable,str(HERE/"calendar_plot.py"),flag,str(source/file),"--output",str(source)],env=env,check=True)
            subprocess.run([sys.executable,str(REACH/"prefix_replay.py"),*flags,"--verify"],env=env,check=True)
    if args.refresh_reports:
        subprocess.run([sys.executable,str(HERE/"comparisons.py"),"--output",str(HERE/"benchmark-comparison.csv")],check=True)
        subprocess.run([sys.executable,str(REACH/"report.py"),"--results",str(REACH),"--output",str(REACH)],check=True)
        source=REACH
        flags=[]
        if "full-qq-weighted-ew" in refresh and not (REACH/"simulated-combined-sideband-scan.json").is_file():
            source=REACH/"full-qq-weighted-ew"
            flags=["--study","simulated_ew_weighted"]
        subprocess.run([sys.executable,str(HERE/"manuscript_table.py"),"--input",str(source),"--output",str(HERE),*flags],check=True)
    if args.refresh_inputs or refresh or args.refresh_reports:
        files = input_set()
        MANIFEST.write_text("".join(f"{digest(p)}  {p.relative_to(REPO).as_posix()}\n" for p in files))
        print(f"Recorded {len(files)} files in {MANIFEST}")
        return
    count=check_manifest()
    out=args.output.resolve()
    if out==HERE or HERE in out.parents or out in HERE.parents:
        parser.error("Select an output directory separate from the release source")
    out.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent,prefix=".ssc-reproduce-") as work:
        work=Path(work)
        target=work/"products"
        done,pending,copied=reproduce(target,work,args.require_complete)
        verified=check_outputs(target, set(copied))
        figures=check_figures(target,work)
        report=dict(verified_input_files=count,reproduced=done,awaiting_inputs=pending,
                    python=sys.version.split()[0],packages={k:importlib.metadata.version(k)
                                                           for k in ("numpy","scipy","matplotlib")},
                    tables_compared_to_release=verified,figures_compared_to_release=figures,
                    archived_inputs_copied=copied)
        (target/"reproduction.json").write_text(json.dumps(report,indent=2)+"\n")
        for source in target.rglob("*"):
            if source.is_file():
                destination=out/source.relative_to(target)
                destination.parent.mkdir(parents=True,exist_ok=True)
                os.replace(source,destination)
    print(f"Verified {count} input checksums, {len(verified)} numerical tables and {len(figures)} figures. Outputs in {out}")
    for item in pending:
        print(f"Awaiting inputs: {item}")


if __name__=="__main__":
    main()
