# Inclusive diphotons with the GEM-era cuts

The inclusive 125 GeV signal uses 165,000 stable-Higgs source events in seven production modes. Each mode has its own fiducial acceptance and reconstruction efficiency. The modern iHixs cross section supplies the normalization for gluon fusion. The forced Higgs decay carries one physical branching fraction of 0.00227. The accompanying particles decay inclusively. A lepton requirement would change that normalization. [Signed-weight rates, cut efficiencies and source counts](mode-rates.json) · [Mass spectra](signal-spectra.csv) · [Selected observables](diphoton-observables.pdf)

We apply the GEM photon thresholds and angular acceptance, electron veto, approximate cluster containment and additional-track veto, a radius-0.45 calorimeter cone with 5 GeV allowance, and the conditional 0.988 trigger efficiency. The core-resolution model uses the correct interaction vertex. GEM's published pointing performance, additional cone energy, leakage and wrong-vertex fraction define separate response alternatives. The additional cone fluctuation can overlap energy smearing and the underlying event in a parameterized detector. Summing its effects in quadrature with each of these variations would impose an unsupported correlation model. [Historical cutflow and ten-mass response](../gem/README.md) · [GEM detector study](https://lss.fnal.gov/archive/other/ssc/ssc-gem-tn-93-373.pdf)

## Processes, perturbative accuracy and overlap

| Process | Physics content and selection |
|---|---|
| ggF, VBF, W⁺H, W⁻H, quark ZH, gluon ZH, ttH | MiNNLOPS ggF reweighted to the iHixs inclusive QCD N³LO rate. POWHEG NLO VBF, MC@NLO quark VH and ttH, and separate loop-induced LO ggZH. Identify both photons from the Higgs. Count failed showers as zero acceptance in the attempted-event denominator. |
| Direct photon pair | MC@NLO direct calculation with its shower and archived generation isolation. It excludes the separate loop-induced box. The selected prompt candidates are genuine photons. |
| Gluon box | LO loop-induced gg → γγ with its own normalization. Combine disjoint inside and outside Born-mass regions before applying a common genuine-pair isolation transfer. |
| Photon + jet, dijet | The photon + jet sample requires a jet to fake one photon. Both photon candidates come from jet fakes in QCD dijets. The archived assignments in the latter give the all-quark result. Include the independent Born-flavour mixture, all-gluon limit, correlated pair and GEM stress alternatives. |
| Dielectrons | Two electrons each pass the linked shower identification and electron veto. The two independent event subsets and the looser near-Z electron veto are tabulated separately. |
| Wγ, Zγ | Full tree-level leptonic matrix elements containing a hard photon. Reconstruct a hard photon and an electron misidentified as another photon. Includes radiative lepton diagrams. |
| Wγγ, Zγγ, ttγγ | Tree-level hard production of two genuine photons with an on-shell W, Z, or top pair and inclusive associated decays. Require both photons to match hard photons. Hard photons from radiative decays outside this on-shell prescription require a separate matching calculation. |
| Independent cone calculation | DIPHOX includes the direct and box terms and single and double parton-to-photon fragmentation. Compare its complete prompt prediction with the direct-plus-box shower estimate. Adding its fragmentation pieces to the latter without a subtraction would double count collinear radiation. |

All spectra are cross sections per bin in fb. The statistical covariance groups different candidate assignments from the same hard collision. The response estimates for positive and negative weights use the same signed normalization. Component covariance matrices are released separately from common detector variations. [Fake response conventions](../../../hgammagamma/SSC_DETECTOR_RESPONSE.md) · [Explicit rare-process cards](cards/) · [40 TeV DIPHOX and 14 TeV validation](diphox/README.md) · [13 TeV fixed-cone data comparison](../gem/atlas13/README.md)

The paired isolation pilot uses the first 20,000 events from each of four independent MC@NLO parents per process. The entire archived parent files are identified by LHE checksum in the compact event packet. Across 70–170 GeV the ratios of the calorimeter selection to the prior jet veto are 0.667 for direct photons and 0.821 for photon + jet. In the 120–130 GeV window the corresponding estimates use just 70 and 33 candidate rows. We propagate the common transfer error and also test the three broader mass slices. These parents overlap the full continuum production. Treat the transfer variations as detector-model checks when interpreting errors from the pooled spectrum. [Paired efficiencies by mass](isolation-transfer.json)

In the 20 GeV interval centred on the Z, the nominal double-electron rate is **3.43 ± 0.20 fb**. Applying the continuum electron-veto probability near the Z gives **609.9 ± 36.0 fb** on the same events. This ratio follows from changing the per-electron veto from 0.0015 to 0.020 twice. It tests the sensitivity of the scan to the working point. Its actual uncertainty depends on the detector response. In 120–130 GeV the two disjoint subsets, each normalized to the full exposure, give **1.66 ± 0.30** and **1.71 ± 0.32 fb**. [Z-peak check](zee.json)

## Reproduce from the frozen hard events on Timur

The offline student command in the [historical run guide](../README.md) uses the compact files in this repository. For a fresh particle-level replay, run the following in the analysis checkout with the project's Python environment, ROOT, Herwig, NumPy, SciPy and uproot. Select a new working directory. All module and dataset paths below refer to the November 2026 Timur installation.

~~~bash
module load herwig/stable
d=discovery/historical/diphoton
sig=discovery/mass_scan/gem_range/lepton_tag/signal
release=/home/shared/HiggsSSC/student-results/ssc40-discovery-20261123
native=/home/shared/HiggsSSC/diphoton/ssc40-20261118
historical=/home/shared/HiggsSSC/student-results/ssc40-historical-20261130/diphoton
parents="$historical/isolation-parents"
events=/home/shared/HiggsSSC/fourlepton/ssc40-20261118/nominal/events
work=$(mktemp -d)
python3 hfourlepton/hwsim/build_plugin.py --source-repo /home/shared/Herwig/src/Herwig-7.3.0/Contrib/hwsim --output-dir "$work/plugin"
plugin="$work/plugin/HwSimAncestry.so"
for src in "$d/response.cc" "$d/rare_response.cc" "$d/isolation.cc" "$sig/measure.cc"; do
    c++ -O2 -std=c++17 -I. "$src" $(root-config --cflags --libs) -o "$work/$(basename "$src" .cc)"
done
python3 "$sig/shower.py" "$events" "$plugin" "$PWD" "$work/showers" --modes gg_h vbf_h wp_h wm_h z_h gg_z_h tt_h --workers 24
python3 "$d/reduce.py" "$work/response" "$work/measure" "$work/signal-events.npz" "$work/showers"
python3 "$d/signal_rates.py" "$work/signal-events.npz" "$work"
python3 "$d/continuum.py" "$release" "$native" "$release/analysis/hgammagamma/HOAnalysis/student_backgrounds/ssc40_v1" "$work/continuum.npz" --workers 18
python3 "$d/box.py" "$release" "$work/box.npz"
python3 "$d/dijet.py" "$release" "$work/dijet.npz"
python3 "$d/zee.py" "$native" "$work/zee.json"
python3 "$d/isolation_shower.py" "$parents" "$plugin" "$work/isolation-showers" --workers 20
python3 "$d/isolation_reduce.py" "$work/isolation" "$work/isolation-showers" "$work/isolation-events.npz"
python3 "$d/isolation.py" "$work/isolation-events.npz" "$work/isolation-transfer.json"
~~~

The student snapshot includes the complete hard LHE inputs, the 230 shower-response packets and the first full ROOT shower shard of each of the five rare photon processes. To generate full particle-level trees for every rare event, add `--keep-all-roots` to the two shower commands. The rare-photon integration uses separate hard samples, each with a finite source denominator. A second, larger single-photon run replaces the two small single-photon pilots. The original two-photon samples enter once. The run names in these commands are used by the packet packer.

~~~bash
mg5="$PWD/MG5_aMC_v3_5_15/bin/mg5_aMC"
python3 "$d/rare_hard.py" "$mg5" "$work/rare" --events 10000 --modes w_gammagamma z_gammagamma tt_gammagamma
python3 "$d/rare_hard.py" "$mg5" "$work/rare-single" --events 100000 --modes w_gamma z_gamma --seed 6440100
python3 "$d/rare_shower.py" "$work/rare" "$work/rare-response" "$plugin" "$work/rare_response" --modes w_gammagamma z_gammagamma tt_gammagamma
python3 "$d/rare_shower.py" "$work/rare-single" "$work/rare-single-response" "$plugin" "$work/rare_response" --modes w_gamma z_gamma
python3 "$d/pack_rare.py" "$work" "$work/rare-packets.tgz"
mkdir "$work/packets"
tar -xzf "$work/rare-packets.tgz" -C "$work/packets"
python3 "$d/rare_summary.py" "$work/packets" "$work"
cp "$d/flavour-transfer.json" "$work/"
mkdir -p "$work/diphox"
cp "$d/diphox/comparison.json" "$work/diphox/"
python3 "$d/background.py" --input "$work" --output "$work"
python3 "$d/sidebands.py" --input "$work" --output "$work"
~~~

The 600,000-event independent Born-flavour check uses PYTHIA 8.318. Install the Python interface with `python3 -m pip install pythia8mc==8.318.3` and run `python3 discovery/historical/diphoton/flavour_mix.py`. The packed rare-event receipts include the LHE, card, plugin and response hashes, event intervals, cross sections and integration errors. A fresh compilation or compression can change file hashes. Use the rates and their Monte Carlo errors when comparing an independently regenerated campaign.

For the fixed-cone replacement, the projected prompt rate fixes the common normalization of the shower shapes in 120–130 GeV. The combined statistical covariance propagates the normalization denominator, while the paired detector-transfer error moves the direct and box components together. The component errors in the window ledger describe the shower counts at fixed weight. The separate DIPHOX numerical integration error is given in the comparison record.

## Mass-dependent photon signal

We generated 48,000 additional gluon-fusion events with PYTHIA 8.318.3 at eight masses from 80 to 160 GeV. Each mass uses four independent 1,500-event showers, the detector code used for the bottom-quark check and the same narrow-region electron veto. The selected mass probabilities are in 0.25 GeV bins relative to the generated mass. Their sum gives the selected probability in a ±10 GeV interval per generated diphoton decay. The central 68% half-widths are 0.65, 0.84 and 0.92 GeV at 80, 125 and 160 GeV. The vintage calculation gives 0.65, 0.81 and 0.97 GeV respectively. The lower acceptance near the Z pole is visible in both generators. The modern 125 GeV higher-order injection uses the seven-mode signed events. [Mass-dependent probabilities, seeds and uncertainties](mass-templates.json)

From the repository root, run `python3 discovery/historical/diphoton/mass_templates.py --output /tmp/mass-templates.json` to recompute the templates from the seed histograms. Add `--response /path/to/response.so` for fresh showers using the same build as for bottom fusion. [Response build](bbh/README.md)

The nominal sideband fit floats a coefficient for the change in photon identification within 10 GeV of the Z pole, in addition to the smooth continuum polynomial. In an alternative fit we fix that step using the training sideband fractions of zero-, one- and two-photon sources and the linked efficiencies 0.86 and 0.96. The largest nominal held-out absolute bias plus one simulation standard error falls from 1.50 to 1.12 reference Higgs yields at 85.5 GeV. The nominal value at 125 GeV is 0.124 in the more restrictive direction for either fit. This comparison uses the same independent parent splits. [Fixed working-point fit](working-point-fit.json) · [All scanned masses](working-point-fit.csv)

## Selected angular distribution

The background-inclusive figure shows the absolute cosine of the photon polar angle in the Collins–Soper frame. Both photons pass the historical selection, the event passes the trigger, and the diphoton mass lies between 80 and 160 GeV. The seven bins span the accepted range from 0 to 0.7. The seven Higgs modes, signed direct-photon and photon–jet samples, disjoint gluon-box mass strata, dijet and dielectron fakes, and five rare processes use the same weights as the mass spectrum. Each independent source collision supplies a vector of bin weights. This preserves the covariance when one collision gives several photon assignments. The common photon-isolation transfer is recorded separately. The 80–160 GeV window contains 106.30 fb of signal and 36,430.46 fb of background. Across its seven angular bins the signal-to-background ratio decreases from about 0.40% centrally to 0.16% near the cut. For every one of the 17 contributors, integrating the angular distribution recovers its mass-window cross section and source covariance. [Stacked angular spectrum](angular-selected.pdf) · [Per-bin rates](angular-selected.csv) · [Per-process integral checks](angular-validation.json)

The student command reconstructs the figure from the compact angles and source covariances. To regenerate the continuum projection from the full Timur release, use the `release`, `native` and `d` locations above. The Python environment for this step also needs uproot. The three jobs read the particle-response inputs and can run independently.

~~~bash
python3 "$d/angular_sources.py" nlo   "$release" "$native" "$work/angular-nlo.npz" --workers 3
python3 "$d/angular_sources.py" dijet "$release" "$native" "$work/angular-dijet.npz" --workers 2
python3 "$d/angular_sources.py" box   "$release" "$native" "$work/angular-box.npz"
cp "$d/signal-events.npz" "$work/"
python3 "$d/angular.py" --sources "$work" --input "$d" --rare-packets "$work/packets" --output "$work"
~~~
