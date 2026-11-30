# Historical four-lepton benchmarks at 40 TeV

We compare two independently generated SSC signal models with the SDC and GEM design studies. The mass scan extends GEM's four-lepton selection below its first published point at 140 GeV. SDC studied the same decay at 120 and 130 GeV with its own trigger and detector response.

## SDC low-mass acceptance

We generated Born-level gluon fusion at 40 TeV with MadGraph5_aMC 3.5.15, the SM plus its effective Higgs–gluon interaction, and the built-in `nn23lo1` PDF. We generated $4e$, $4\mu$ and $2e2\mu$ together through off-shell neutral weak currents, including same-flavour interference. Each mass sample has 10,000 hard events with unrestricted lepton phase space. The pole width used for the shape generation is 4 MeV. For the absolute LO check we rescale the integrated cross section by the generated width divided by the physical width in the narrow-width approximation. We also generated 5,000 independent stable VBF Higgs events at each of 120, 130, 140 and 160 GeV, excluding $s$-channel vector-boson production. To calculate the acceptance in VBF we boost independent scalar decays through the Higgs rest frame into the VBF event. The VBF rate includes the published $H\to4\ell$ branching fraction for electrons and muons once. These are mass-specific cross sections for the benchmark. The nominal 125 GeV SSC result uses the seven production samples and normalizations of the higher-order production campaign. [LHC Higgs Cross Section Working Group, total widths and four-fermion branching fractions](https://twiki.cern.ch/twiki/bin/view/LHCPhysics/CERNYellowReportPageBR2010)

We require two leptons with $p_T>20$ GeV and four with $p_T>10$ GeV, all within $|\eta|<2.5$. Of the four leading leptons we choose the opposite-sign, same-flavour pair closest to the $Z$ mass. It must be within 10 GeV of the pole. The remaining pair must have the same flavour, opposite charges and mass above 20 GeV. For the signal we apply SDC's four-lepton isolation efficiency of 0.78, the identification probability $0.85^3\times0.95$ and the Gaussian fraction in a two-standard-deviation window. The geometric acceptance is evaluated before these efficiencies. SDC's “40 events” at 140 GeV refers to roughly 250 produced events after acceptance and efficiency. Its 130 and 120 GeV comparisons refer to the window. [SDC Technical Design Report, §3.2.2, Figs. 3-15–3-18](https://lss.fnal.gov/archive/design/fermilab-design-1992-03.pdf#page=61)

For the SDC continuum we apply the same cuts to independent $q\bar q\to4\ell$ NLO and loop-induced $gg\to4\ell$ LO events. We use SDC's 140 GeV resolutions of 0.8 GeV for four muons and 1.9 GeV for four electrons measured calorimetrically, add 0.5 GeV in quadrature to the electron term, and take the RMS for the nominal flavour mixture. We scale this combined width linearly with mass, convolve a Gaussian with the selected continuum and repeat at 0.8 and 1.2 times the nominal width. This approximates SDC's fitted common mass window. `sdc-continuum.json` gives each contribution. `sdc_hf.py` separately implements SDC’s event-level isolation rejection of 100 for $Zb\bar b$ and dileptonic $t\bar t$. Its shower-level control uses the four highest-$p_T$ dressed leptons, the same pair and trigger cuts, and the same Gaussian window. The historical model for these controls is distinct from the GEM isolation test below. We evaluate the prompt $t\bar t Z$ contribution with its own shower and SDC's unit isolation factor for its four prompt leptons. [SDC Technical Design Report, pp. 3-19–3-22](https://lss.fnal.gov/archive/design/fermilab-design-1992-03.pdf#page=62)

At 130 GeV the modern calculation gives **16.13 signal and 1.75 ± 0.15 background events** in 10 fb⁻¹ under the SDC definitions. SDC quotes 18 and 3.5. Of our 1.75 background events, 1.46 are prompt neutral-current, 0.29 come from the parametrized Zbb and dileptonic top rejection, and 0.003 from direct-lepton ttZ. At 120 GeV the corresponding signal and total background are 2.95 and 0.83 ± 0.12 events, compared with approximately 3.6 and 1.75. SDC applies no extra isolation rejection to ttZ assuming four prompt leptons, and a factor of 0.01 to top and Zbb. We evaluated 100,000 unbiased showers per heavy-flavour process and 2,500 dileptonic ttZ showers for that comparison. Zero or few survivors lead to an asymmetric finite-MC uncertainty. The historical background normalization remains approximately twice the modern estimate even after including the reported processes. The acceptance and nominal resolution use parametric detector approximations. The historical and current hard-scattering rates also differ. [SDC comparison including component errors](benchmarks.csv) · [ttZ projection](sdc-ttz.json) · [SDC backgrounds, pp. 3-21–3-23](https://lss.fnal.gov/archive/design/fermilab-design-1992-03.pdf#page=64)

## GEM candidate and mass response

We replay §6.2 directly on saved Herwig/HwSim showers using the electron and muon response functions in the project's four-lepton analyzer. All four leptons must have $p_T>10$ GeV, $|\eta|<2.5$ and less than 5 GeV of excess transverse energy within $R=0.35$. Electrons exclude the calorimeter crack at $1.01<|\eta|<1.16$. We form two disjoint opposite-sign, same-flavour pairs and require the higher dilepton mass in [70, 100] GeV and the lower in [10, 100] GeV. When several pairings pass, proximity of the higher mass to $m_Z$ ranks them. The implementation marginalizes the electron and muon identification outcomes and applies the channel trigger efficiency. It uses the project's $R=0.1$ photon dressing and fast detector response. The earlier `gem` analyzer also imposed a 4 GeV veto on all opposite-sign same-flavour masses. Our selection applies the two published pair windows directly. [GEM §6.2 and Tables 21–22](https://lss.fnal.gov/archive/other/ssc/ssc-gem-tn-93-373.pdf#page=66)

`gem-signal.json` gives the reconstructed masses, central 68% half-widths and ggF signal templates across the low-mass region. Their normalizations use the Born inputs of the validation sample. The paper's discovery injection instead uses the full higher-order 125 GeV signal in `archive-spectra.json`. Each flattened bin index is $140f+b$, with flavours $4e,4\mu,2e2\mu$ numbered from zero and half-GeV bins starting at 100 GeV. `source_covariance_fb2` stores the upper triangle of the Poisson Monte Carlo covariance. Different hypotheses from a single shower are summed in each bin before taking their outer product. The normalization is the target rate from the archive times the selected weighted sum divided by the **pre-shower** weight sum. Use `1000` to convert its pb normalization to fb.

The HF replay uses the same selection in three million unbiased $Zb\bar b$ and dileptonic $t\bar t$ events. For the integrated upper bound we count source collisions with any accepted identification outcome. The one-sided Poisson upper mean on this count multiplied by the largest process cross section per generated event bounds the sum for these three processes. This conservative construction covers potential positive correlations among reconstruction alternatives. Independent generator samples, uniform positive weights within each control stratum, negligible small-probability Poisson approximation error, and zero response for a failed shower enter this calculation. The broad-window bound can bound an individual subwindow, but the three controls give limited information about how to distribute that rate in mass or lepton flavour. An additional fake-lepton model is needed for other $Z+X$ contributions.

Using GEM Table 22 at 140 GeV, each flavour has its own two-width window. Multiplying the three linearly interpolated Poisson tails as in GEM §3.2 gives 10.97σ at 10 fb⁻¹, compared with the published 11σ. At 150 and 160 GeV the same procedure gives 13.73σ and 8.43σ, compared with 13σ and 8.1σ. Pooling the counts before applying the Poisson tail instead gives 10.69σ, 13.44σ and 8.10σ. The product of the three tails is included to reproduce the historical convention. The joint discovery search uses an independently calibrated statistic. [GEM §§3.2, 6.2 and Table 22](https://lss.fnal.gov/archive/other/ssc/ssc-gem-tn-93-373.pdf#page=68)

At 125 GeV changing the four lepton thresholds from 10 to 8 GeV increases the selected ggF signal by 43.1 ± 2.4%. Raising them to 12 GeV reduces the signal by 36.5 ± 1.5%. Moving the isolation cone from 0.30 to 0.35 changes the signal by −10.9 ± 0.9% at 125 GeV and −10.3 ± 0.6% at 140 GeV. These are paired variations on identical showers. GEM reports a 7% ggF-like signal loss and a greater than 50% reduction of the jet background in its intermediate-mass study. Our full three-million-event historical-cut replay yields zero Zbb and dileptonic top candidates in the entire 100–170 GeV mass interval. The joint one-sided 95% upper limit is 0.5456 fb. Numerical coincidence with the classifier bound follows from observing zero in both selections using the same simulated exposures. [Threshold variations](thresholds.json) · [Cone test](isolation.json) · [Full unbiased upper bound](hf.json)

The full nominal reconstruction uses 999,702, 999,693 and 999,726 saved quark-continuum showers for $4e$, $4\mu$ and the mixed flavour, respectively, together with all signal and gluon-continuum showers. The original signed pre-shower sums normalise the accepted spectra. In 120–130 GeV the signal is $1.761\pm0.030$ fb and the irreducible continuum is $0.2907\pm0.0091$ fb. These errors count independent generated sources, grouping every detector outcome originating in one collision. All 27 distributions and their covariances reproduce from the compact candidate archive. The pre-mass observables add the five simulated rare prompt samples. [Full mass spectra](archive-spectra.json) · [Full weighted candidates](candidates.npz) · [Full selected observables](observables.json)

The separately audited early release uses all 24 signal and gluon-continuum samples, and the first 200,000 saved showers in each of the three million-event quark-continuum samples. Source indices and signed generator weights were checked against the original metadata, with the signed-weight mean within 0.79 standard errors of the full sample for every flavour. In 120–130 GeV the signal is 1.761 ± 0.030 fb and the irreducible background is 0.310 ± 0.020 fb. Candidate records permit a student to rebuild all 27 mass spectra and their upper-triangular covariances. [Audited prefix spectra](archive-prefix200k.json) · [Source-level prefix candidates](prefix200k-candidates.npz)

## Reproduce

From a student checkout with the discovery Python dependencies, rebuild the paper-ready comparison and run the phase-space, source-covariance and confidence-bound tests:

```sh
python3 discovery/historical/fourlepton/packets.py replay discovery/historical/fourlepton/candidates.npz /tmp/ssc-fourlepton-full.json
python3 discovery/historical/fourlepton/report.py --output /tmp/ssc-fourlepton-comparison
python3 -m unittest discover -s discovery/historical/fourlepton -p 'test*.py'
```

The following commands rebuild the event-level inputs on Timur from the repository root. Set `work` to a new directory on a filesystem with sufficient space. For the archived samples the generated events remain in the shared archive. MadGraph uses Python 3.11 or newer. The generator makes its combined SM plus Higgs–gluon model inside the private MadGraph installation.

```sh
source /etc/profile.d/modules.sh
module load herwig/stable
source "$HOME/hep/bin/activate"
bench="$PWD/discovery/historical/fourlepton"
work="$HOME/ssc-fourlepton-historical-replica"
mkdir -p "$work"
tar xzf LTS_MG5aMC_v3.5.15.tgz -C "$work"
mg="$work/MG5_aMC_v3_5_15/bin/mg5_aMC"
python "$bench/generate.py" "$mg" "$work/samples"
python "$bench/generate.py" "$mg" "$work/vbf" --mode vbf --masses 130 120 140 160 --events 5000
for m in 110 120 125 130 140 150 160; do
  python "$bench/shower.py" "$work/samples/ggH4l/Events/m$m/unweighted_events.lhe.gz" hfourlepton/HW-template.in "$work/shower$m" --seed "$((842000+m))"
done
c++ -O2 -std=c++17 -Ihfourlepton/LOAnalysis/Code "$bench/gem_cutflow.cc" -o "$work/gem_cutflow" $(root-config --cflags --libs)
c++ -O2 -std=c++17 -Ihfourlepton/LOAnalysis/Code "$bench/sdc_control.cc" -o "$work/sdc_control" $(root-config --cflags --libs)
archive=/home/shared/HiggsSSC/fourlepton
nominal="$archive/ssc40-20261112/manifest_ssc.json"
controls="$archive/ssc40-20261118/controls"
python "$bench/sdc.py" "$work/samples/ggH4l/Events" "$work/sdc.json"
python "$bench/vbf_decay.py" "$work/samples/ggH4l/Events" "$work/vbf/vbfH/Events" "$work/sdc-vbf.json"
python "$bench/shapes.py" "$work/sdc.json" "$work" "$work/gem_cutflow" "$work/gem-signal.json"
python "$bench/sdc_continuum.py" "$nominal" "$work/sdc-continuum.json"
python "$bench/sdc_hf.py" "$controls" "$work/sdc_control" "$work/sdc-hf.json"
python "$bench/replay.py" "$nominal" "$work/gem_cutflow" "$work/nominal-candidates" "$work/archive-spectra.json"
python "$bench/heavy_flavour.py" "$controls" "$work/gem_cutflow" "$work/hf-candidates" "$work/hf.json"
python "$bench/isolation.py" "$work" "$work/gem_cutflow" "$work/isolation.json"
python "$bench/soft_lepton.py" "$work" "$work/gem_cutflow" "$work/thresholds.json"
python3 "$bench/hf_sidebands.py" "$controls" "$work/hf-sidebands.json"
# After generating the extra prompt samples, point rare at the directory containing ttZ.
python "$bench/sdc_ttz.py" "$rare/ttz" "$work/sdc_control" "$work/sdc-ttz.json"
python "$bench/report.py" --inputs "$work" --output "$work/report"
```

The archived single-lepton response provides an exact early rejection for sources with fewer than four fiducial, isolated leptons. For a direct comparison with an unindexed raw shower, run `gem_cutflow shower.root SEED selected.csv` and compare the CSV with `gem_cutflow shower.root SEED indexed.csv original_ssc_analysis.root`. Both arguments must refer to the same shower and detector seed. Each saved file contains the source index, reconstructed flavour, mass, signed generator weight and probability of the detector outcome. `sdc.json` records the LHE checksum. Event seeds, masses, effective coupling model, beam energy, PDF and cuts are specified by `generate.py`. Dates and MadGraph logs in generated files can change their hashes on a new machine. Compare the cutflows and rates using the reported MC precision.

The three million unbiased $Zb\bar{b}$ and dileptonic $t\bar{t}$ events also provide independent loose-isolation controls. In the 110–160 GeV scan, a loose threshold of 10 GeV gives five three-pass, one-fail collisions and two two-pass, two-fail collisions. The corresponding weighted rates are $0.388\pm0.174$ and $0.171\pm0.124$ fb. There are two and zero in 120–130 GeV. Relaxing the loose threshold to 15 GeV gives nine and five across the scan, and three and one in the narrower interval. No event passes all four tight requirements. These counts use the four leading crack-accepted leptons per archived hypothesis, reconstruct masses in the massless approximation, and marginalise the detector response before applying the trigger. The two loose thresholds overlap. Their yields and the inclusive mass windows must not be multiplied as independent controls in a likelihood. [Flavour and disjoint-shard control counts](hf-sidebands.json)

For the same 200,000-per-flavour quark sample, the two distributions before the final mass plot are the transverse momentum of the softest selected lepton and the mass of the lower-mass opposite-sign, same-flavour pair. Their integrals use $110<m_{4\ell}<160$ GeV. Each of the 27 nominal samples and five completed rare prompt samples has a separate prediction and source covariance in each flavour. The replay recomputes the detector response on the original global source index and verifies the four-lepton mass and weight of every response hypothesis against the mass analysis. [Selected lepton and dilepton distributions](observables-prefix200k.json)
