# The GEM inclusive diphoton benchmark

We generated 300,000 Higgs events and 400,000 continuum events in 40 TeV proton–proton collisions using PYTHIA 5.6, JETSET 7.3 and the EHLQ set 1 parton densities. At 120 GeV the inclusive signal rate agrees with GEM to 0.4%. After photon identification and the angular cut our signal is **64.49 ± 0.72 fb**, compared with **74 fb** in GEM. The final direct continuum is **209.1 ± 6.8 fb/GeV**, compared with **170 fb/GeV**. The quoted errors describe the variation across independent simulation seeds. GEM gave rounded central values for these observables. [GEM §§3–4 and Tables 4, 12, 14, 18](https://lss.fnal.gov/archive/other/ssc/ssc-gem-tn-93-373.pdf) · [Comparisons, ratios and cut definitions](comparison.csv) · [Cutflow](cutflow.csv)

| Observable | 120 GeV simulation | 120 GeV GEM | 140 GeV simulation | 140 GeV GEM |
|---|---:|---:|---:|---:|
| Inclusive signal before the ggF correction [fb] | 209.27 ± 0.79 | 211 | 180.86 ± 0.69 | 180 |
| Inclusive signal with the ggF correction [fb] | 292.14 ± 1.02 | 291 | 253.01 ± 0.91 | 255 |
| Signal after kinematics, isolation and identification [fb] | 79.11 ± 0.87 | 96 | 70.31 ± 0.25 | 88 |
| Signal after the additional angular cut [fb] | 64.49 ± 0.72 | 74 | 56.70 ± 0.29 | 66 |
| Signal core width [GeV] | 0.796 ± 0.008 | 0.84 | 0.865 ± 0.010 | 0.91 |
| Direct continuum after identification [fb/GeV] | 327.4 ± 7.4 | 330 | 209.3 ± 5.6 | 210 |
| Direct continuum after the angular cut [fb/GeV] | 209.1 ± 6.8 | 170 | 126.8 ± 3.7 | 100 |
| Direct continuum plus GEM's jet fakes [fb/GeV] | 290.9 ± 6.8 | 250 | 166.0 ± 3.7 | 140 |

The two 10 fb⁻¹ mass spectra show expectations in 1 GeV bins using independently generated Higgs and direct-photon events. The jet components interpolate the published rates after all cuts in Table 14. GEM describes the dielectron contribution as negligible in these windows. A separate LHC benchmark tests fragmentation near the peak with the ATLAS unfolded spectrum. [Mass spectra (PDF)](diphoton-mass.pdf) · [Spectrum per component](spectrum.csv) · [ATLAS cone-isolation comparison](atlas13/README.md)

## Signal and detector response

The historical mixture includes subprocesses 3, 102, 123 and 124 for quark annihilation, gluon fusion and neutral- and charged-current vector-boson fusion. We set the top mass to 140 GeV and the bottom mass to 5 GeV. PYTHIA includes the branching fraction for the enabled diphoton decay in its reported rate. Each gluon-fusion event receives GEM's factor of 1.5. The samples cover 80, 90, 100, 110, 120, 125, 130, 140, 150 and 160 GeV, with six independent seeds of 5,000 events at each mass. All rates are before the conditional 98.8% trigger efficiency unless explicitly labelled. [Generator driver](higgs.f90) · [Mass-dependent acceptances and widths](mass-response.csv)

We trace both genuine photons back to the Higgs. We require each reconstructed photon to satisfy $p_T>20$ GeV and $0.1<|\eta|<2.5$, excluding $1.01<|\eta|<1.16$. We smear energies with the project's GEM calorimeter parameterisation. For each photon the isolation sums transverse energies in a radius-0.45 cone outside its five-by-five electromagnetic cluster, using cells with energy above 0.5 GeV. The cells represent point deposits of showered particles. We fold the energy around the candidate with the published mean-subtracted cone-noise distribution and the 5 GeV margin, taking independent cone fluctuations. The per-photon shower efficiency is 90%. The electron-veto photon efficiencies are 86% within 10 GeV of the Z mass and 96% elsewhere. The angular cut is $|\cos\theta^*_{\rm CS}|<0.7$ in the Collins–Soper frame. GEM specifies the photon angle in the pair rest frame. The beam-axis convention at finite recoil is ours. [Selection and common cell implementation](response.cc) · [GEM calorimeter, trigger and isolation](https://lss.fnal.gov/archive/other/ssc/ssc-gem-tn-93-373.pdf#page=18)

Applying the original detector model to simulated particles still leaves uncertainty in its calorimeter and track response. Removing the additional cone-noise fluctuation on the same events gives 73.71 ± 0.89 and 64.68 ± 0.29 fb after the angular cut. This variation tests the size of the acceptance change. The electromagnetic energy smearing still includes thermal and pileup terms. The nominal core width uses the generated photon directions and half the interval between the 15.87 and 84.13 percentiles. An alternative polar-angle smearing of $(40/\sqrt E+0.5)$ mrad in the barrel and $(50/\sqrt E+0.5)$ mrad outside it gives widths of 1.005 ± 0.008 and 1.078 ± 0.013 GeV. The cutflow also gives the peak yield if all 5% wrong-vertex events miss the signal window. External material, conversion histories and detailed strip likelihoods enter only through the quoted efficiency choices. [GEM Tables 6–11](https://lss.fnal.gov/archive/other/ssc/ssc-gem-tn-93-373.pdf#page=37)

## Direct continuum and fixed-mass sensitivity

We generate the Born and quark-box processes together (18 and 114). We apply the ratio of NLL to Born-plus-box read from GEM Figure 12, as a function of reconstructed mass, to reproduce its historical normalization procedure. The ratio is about 2.25 at 120 GeV and 2.30 at 140 GeV. The original NLL result already includes configurations with fragmentation photons. The ratios come from vertical separations of the plotted lines in a 120 dpi rendering (about 380 pixels per decade). Their precision is limited by the printed line widths, of order a few percent. The Born and box histograms are saved separately in each seed record before this correction. The nominal generation has hard mass 60–240 GeV and partonic transverse momentum above 12 GeV. Independent 8 GeV runs check the latter threshold. The reported densities average over $m_H\pm3$ GeV. The photon spectra agree with GEM around the identification stage but the angular selection accepts about 64% of our direct photons at 120 GeV compared with about 52% from GEM's rounded tables. [GEM Fig. 12 and §4.2](https://lss.fnal.gov/archive/other/ssc/ssc-gem-tn-93-373.pdf#page=49) · [Input ratios and continuum driver](simulate_direct.py)

In GEM's own $m_H\pm2\sigma_m$ fixed-mass windows, the rounded Table 18 signal and background give $S/\sqrt{B}=7.71$ and 8.83 at 10 fb⁻¹, compared with the published 7.8 and 9.0. GEM's variation doubling photon–jet and quadrupling dijet gives **6.39 and 7.52**. It raises the corresponding known-mass luminosities from **4.20 to 6.12 fb⁻¹** and **3.21 to 4.42 fb⁻¹**. We add only the changes in the rounded component rates to the published total, avoiding a spurious residual from the rounded tables. Substituting the nominal simulated signal and corrected direct background, with the published jet fakes and the same windows/statistic, gives **6.37 ± 0.22 and 5.09 ± 0.13 fb⁻¹**. These comparisons hold each trial mass fixed, use historical signal rates and quantify the impact of the discrepancies before any 125 GeV global discovery calculation. [Jet variation](historical-counting.csv) · [Stepwise fixed-mass comparison](matched-reach.csv)

## Replication

From the repository root, the compact seed records regenerate both the spectrum and the numerical tables. Install the packages in `discovery/requirements.txt`. Use a separate directory for a byte comparison.

```bash
python3 discovery/historical/gem/benchmark.py --output /tmp/ssc-gem-benchmark
diff -u discovery/historical/gem/comparison.csv /tmp/ssc-gem-benchmark/comparison.csv
python3 discovery/historical/gem/atlas13/compare.py --output /tmp/ssc-atlas13-diphoton
```

For a fresh simulation, install ROOT (with `root-config`), a C++17 compiler and GNU Fortran. The build checks the original PYTHIA 5.6 and JETSET 7.3 distribution hashes before compiling. The two runs use disjoint seeds. By default each uses four workers. Code, seed, generated count, selected cross sections and mass histograms are sufficient to reconstruct the results. The vintage generator returned both photons for every event. Its logs contain nine JETSET type 4/5 messages across the 300,000 signal events, recorded by seed, and zero such messages across the continuum runs. Statistical errors come from independent-seed variation, including the cross-section integration. [Signal receipts](signal-runs.json.gz) · [Continuum receipts](direct-runs.json.gz) · [PYTHIA archive](https://pythia.org/pythia6/)

```bash
gem=discovery/historical/gem
work=$(mktemp -d)
bash "$gem/build.sh" "$work"
python3 "$gem/simulate.py" "$work/gem-signal" --output "$work/signal.json.gz"
python3 "$gem/simulate_direct.py" "$work/gem-continuum" --output "$work/direct.json.gz"
python3 "$gem/benchmark.py" --signal "$work/signal.json.gz" --direct "$work/direct.json.gz" --output "$work/results"
```
