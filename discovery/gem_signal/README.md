# A 125 GeV Higgs in the 1993 GEM diphoton search

At a 40 TeV proton–proton SSC, updating the Higgs signal in GEM's inclusive diphoton search gives a median local 5σ threshold of **0.93 fb⁻¹**, or **1.12 months** at the design delivery of 10 fb⁻¹ per year. Applying GEM's own counting formula gives **0.875 fb⁻¹**, compared with **4.00 fb⁻¹** from the historical signal inputs interpolated to 125 GeV. All rows use the same GEM background and mass resolution. The clock starts at design delivery.

| Signal at 125 GeV | Signal in window [fb] | GEM 5σ [fb⁻¹] | Design months | Exact median 5σ [fb⁻¹] | Design months |
| --- | ---: | ---: | ---: | ---: | ---: |
| Historical inputs, interpolated | 68.76 | 4.000 | 4.80 | 4.121 | 4.94 |
| Updated rates, historical acceptance | 139.42 | 0.973 | 1.17 | 1.032 | 1.24 |
| Updated rates and angular acceptance | 147.04 | 0.875 | 1.05 | **0.930** | **1.12** |
| Also counting inclusive WH, ZH and ttH | 155.49 | 0.782 | 0.94 | 0.834 | 1.00 |

![Expected GEM counting significance versus integrated luminosity for the three signal assumptions. Markers show the five-sigma crossings.](reach.png)

The figure uses GEM's high-count statistic. For accepted signal and background cross sections $s$ and $b$, it gives $L_5=25b/s^2$. The exact column gives the first exposure at which an integer count threshold has a one-sided background-only tail probability at most Φ(−5) and a signal-plus-background discovery probability of at least 50%. In the nominal update this requires 841 events, with 703.86 background and 136.81 signal events expected at that exposure. Both definitions test the single mass of 125 GeV with a known background. A scan across unknown masses and an accelerator ramp-up would require additional inputs. [GEM Eq. 9](https://lss.fnal.gov/archive/other/ssc/ssc-gem-tn-93-373.pdf#page=31) · [Numerical results](results.json)

## Reconstructing GEM at 125 GeV

GEM tabulated 120 and 140 GeV. Linear interpolation of its inclusive signal, signal after the photon selection, and signal after the angular cut gives 282, 94 and 72 fb, respectively. The mass resolution is 0.85 GeV by interpolation of the 120 and 130 GeV entries. The ±2σ window spans 123.30–126.70 GeV and contains 95.5% of the signal under GEM's prescription. The interpolated background density is 222.5 fb/GeV, giving **756.5 fb** in that window. These inputs yield 7.71σ and 8.83σ at 10 fb⁻¹ when evaluated at the two original signal masses with their corresponding widths and backgrounds. GEM quoted 7.8σ and 9.0σ using its original calculation. [Mass resolutions, Table 6](https://lss.fnal.gov/archive/other/ssc/ssc-gem-tn-93-373.pdf#page=37) · [Signal cut flow, Table 12](https://lss.fnal.gov/archive/other/ssc/ssc-gem-tn-93-373.pdf#page=42) · [Background and significance, Table 18](https://lss.fnal.gov/archive/other/ssc/ssc-gem-tn-93-373.pdf#page=48)

## Updating the signal

The reference calculation uses ggF (226.822 pb from the project's pure heavy-top effective-theory iHixs N³LO normalization), VBF (22.296 pb from the NLO event sample), and bottom fusion (2.77 pb from the 40 TeV five-flavour NNLO table). Applying the project's branching fraction of 0.00227 once gives 571.79 fb before cuts, compared with GEM's 282 fb. GEM's own ggF correction is already present in its historical rate. The fourth row explores adding WH, ZH and ttH events to the same inclusive search. GEM describes these processes in connection with its lepton tag and gives an aggregate inclusive cut flow. The fourth row counts the extra photons in the inclusive selection alone. [GEM production mechanisms, §3.1](https://lss.fnal.gov/archive/other/ssc/ssc-gem-tn-93-373.pdf#page=27) · [Working-group 40 TeV cross sections, §4](https://twiki.cern.ch/twiki/bin/view/LHCPhysics/HiggsEuropeanStrategy#4_Higgs_cross_sections_for_HE_LH) · [Project production rates](inputs/mode_rates.json)

For the rates-only row all modes use GEM's full acceptance of 72/282 before the mass window. For the kinematic update we use GEM's aggregate efficiency of 94/282 **before** the angular cut, then estimate the angular acceptance mode by mode.

1. From 165,000 archived stable-Higgs production events, decay each scalar isotropically to two photons using angular quadrature. For each mode measure the fraction $P_i$ passing the photon transverse-momentum and geometric cuts, and the fraction $Q_i$ also passing the angular cut. The conditional hard-event angular efficiency is 80.89% in ggF and 78.15% in VBF. Bottom fusion uses the ggF shape as a proxy.
2. In our independent reconstructed sample of 100,000 generated ggF events, 81.03 ± 0.28% of selected diphotons pass the Collins–Soper cut |cos θ*| < 0.7. Of these, 95.67 ± 0.16% enter GEM's mass window, consistent with its 95.5% prescription. Errors here come from the finite weighted sample. The reconstructed pre-angular mass spectrum reproduces the published 55-bin ggF template. [Reconstructed ggF measurements](inputs/ggf_kinematics.json) · [Production-mode kinematics and input hashes](inputs/hard_acceptance.json)
3. Multiply each $Q_i$ by two common factors. The first sets the reference production mixture's mean pre-angular acceptance to 94/282 and equals 0.72935. The second matches the hard-event ggF ratio $Q_{gg}/P_{gg}$ to the reconstructed angular efficiency and equals 1.00182. Applying GEM's 95.5% window fraction gives **132.40 fb ggF**, **13.02 fb VBF** and **1.62 fb bottom fusion**. As a separate check, direct reconstructed ggF alone gives 130.96 ± 1.09 fb in the window.

GEM's published aggregate efficiency supplies the photon identification, isolation and other losses before the angular cut. Its calorimetric isolation and vertex reconstruction differ from the project's simplified photon response. The common efficiency transfer is therefore a modeling assumption, particularly for associated production. Changing the rest-frame axis to either boosted proton beam gives 0.950 and 0.963 fb⁻¹ for the exact median. Varying just the iHixs ggF scale at fixed acceptance gives 0.920–1.001 fb⁻¹. Omitting the bottom-fusion yield gives 0.951 fb⁻¹. Each check changes one input. The background and mass-resolution uncertainties would need a separate study. [GEM photon selection, §4.2](https://lss.fnal.gov/archive/other/ssc/ssc-gem-tn-93-373.pdf#page=40) · [Individual variations](results.json)

The project's separate **3.61 fb⁻¹** diphoton projection uses a ggF signal, the simulated continuum and fakes, a different photon selection, and a sideband fit with a finite-simulation uncertainty. The comparison within the table above isolates the signal update using a common search and background. [Modern sideband analysis](../README.md)

## Reproduce

Run from the repository root with the discovery Python dependencies. The three compact input records are included. Reproducing the table and figure only requires those records and the existing discovery data.

```bash
python3 -m pip install -r discovery/requirements.txt
python3 discovery/gem_signal/project.py --output discovery/gem_signal/results.json --plot discovery/gem_signal/reach.png
```

The optional commands below rebuild the compact event measurements from the shared Timur archives. The reconstructed-tree reader also requires uproot. Each command writes a JSON record to standard output.

```bash
python3 discovery/gem_signal/measure_ggf.py --dataset /home/shared/HiggsSSC/diphoton/ssc40-20261118 --spectra discovery/data/spectra.tar.gz
python3 discovery/gem_signal/extract_mode_rates.py /home/shared/HiggsSSC/fourlepton/ssc40-20261118/manifest_ssc.json
python3 discovery/gem_signal/hard_acceptance.py /home/shared/HiggsSSC/fourlepton/ssc40-20261118/nominal/events
```
