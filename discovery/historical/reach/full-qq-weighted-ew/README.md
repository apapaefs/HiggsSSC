# Historical-selection discovery estimates

The search uses the full three quark-initiated four-lepton streams at 40 TeV, the gluon-initiated continuum, seven Higgs production modes and 8 rare prompt four-lepton samples. The true Higgs mass is 125 GeV. The photon search tests 80–160 GeV and the lepton search tests 110–160 GeV in 0.5 GeV steps. Three non-Higgs electroweak four-lepton plus two-jet samples use explicit full-matrix-element importance weights, target-colour showers and the same detector reconstruction. Their source covariance enters the Monte Carlo stress test.

An independent direct fixed-order integration of the loose true-mass region from 116 to 134 GeV gives a substantially smaller central value than matrix-element importance sampling. The finite integration and effective weight counts leave this discrepancy unresolved. Recalibrating the full EW template at zero and four times its nominal value measures the impact of this uncertainty on the discovery calculation. The largest accepted shower in the 110–160 GeV EW projection contributes about 59% of its rate and reconstructs at 157 GeV. [EW source covariance and direct comparisons](ew-profile.json) · [Coherent photon and EW null test](ew-photon-common-threshold.json)

| Channel | Fixed mass 50% / 90% [fb⁻¹] | Global 50% / 90% [fb⁻¹] | Global 50% / 90% [design months] |
|---|---:|---:|---:|
| Diphotons | 2.82 / 4.46 | 3.40 / 5.12 | 4.08 / 6.15 |
| Four leptons | 4.29 / 7.95 | 5.18 / 9.15 | 6.21 / 10.98 |
| Combined | 1.71 / 2.89 | 2.11 / 3.38 | 2.53 / 4.06 |

The nominal photon calculation estimates its normalization from the two sidebands. The continuum and lepton shapes use the indicated simulation. Design months assume 10 fb⁻¹ per year. The local values treat the mass as known. The global values calibrate the entire search before injecting a 125 GeV signal. [Complete tables](discovery-summary.csv)

| Combined test | Sufficient global 50% / 90% [fb⁻¹] | Design months |
|---|---:|---:|
| Photon transfer, electroweak range and unrestricted heavy flavour | 5.38 / 8.44 | 6.45 / 10.13 |
| Also allowing instrumental electrons | 7.50 / 11.19 | 9.00 / 13.42 |

| Fixed combined statistic and null alternatives | Global 50% / 90% [fb⁻¹] |
|---|---:|
| 21 photon spectra, nominal electroweak background | 2.54 / 4.23 |
| 11 electroweak spectra, nominal photon continuum | 2.14 / 3.41 |
| 21 photon and 11 electroweak spectra together | 2.80 / 4.57 |

These finite-family values use central other prompt backgrounds and zero heavy flavour and instrumentals. With the original four-lepton-only score held fixed, the 11 EW alternatives require 5.38 / 9.64 fb⁻¹. The matched nominal comparison gives 5.17 / 9.20 fb⁻¹. Sparse lepton counts yield discrete rejection regions. [Matched score and common luminosity grid](ew-fourlepton-matched-score.json)

The protected tests use their measured upper photon transfer at every mass and the observed empty heavy-flavour controls. Their false-positive bound covers repetitions of the independent auxiliary simulation and collision data together. Their power is computed for nominal prompt signal and backgrounds, with zero instrumental and heavy-flavour yields. At 125 GeV the instrumental electron upper rate is 1.102 fb in the three flavour windows, conditional on the GEM jet-to-electron transfer, the two visible momentum assignments and the range of pair correlations. The source Monte Carlo variation and its covariance are tabulated separately. [Joint calculation](simultaneous.json) · [Muon and conversion opportunities](instrumental-sweep.json)

The mock calendar uses 4 July and 13 December of 2003–2006 with a 16-day analysis lag. Every scheduled examination uses the accumulated collision data. The false-positive probability is controlled jointly over all 1,288 mass and calendar opportunities. The table gives the first projected seminar at which the probability of identifying the true mass reaches the indicated value. The 2006 exposure repeats the 2005 daily activity pattern at design luminosity.

| Schedule, allowing instrumental electrons | 50% discovery | 90% discovery |
|---|---|---|
| LHC-like | 2005-12-13 | 2006-07-04 |
| Slower SSC | 2006-07-04 | 2006-12-13 |

[Scheduled announcement probabilities](scheduled-looks-ew.json) · [Discovery power with background uncertainties](uncertainty-power.pdf) · [Nominal discovery-power and local-probability curves](sideband-discovery-probability.pdf)

Reproduce the estimates from the repository root with the following command.

~~~sh
python3 discovery/historical/reach/prefix_replay.py --weighted-ew --jobs 4 --output /tmp/ssc-full-quark-check
~~~
