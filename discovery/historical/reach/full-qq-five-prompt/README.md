# Historical-selection discovery estimates

The search uses the full three quark-initiated four-lepton streams at 40 TeV, the gluon-initiated continuum, seven Higgs production modes and 5 rare prompt four-lepton samples. The true Higgs mass is 125 GeV. The photon search tests 80–160 GeV and the lepton search tests 110–160 GeV in 0.5 GeV steps. This checkpoint includes ttZ, WWZ, WZZ and the two disjoint ZZZ samples. The three electroweak four-lepton plus two-jet samples are pending in this calculation.

| Channel | Fixed mass 50% / 90% [fb⁻¹] | Global 50% / 90% [fb⁻¹] | Global 50% / 90% [design months] |
|---|---:|---:|---:|
| Diphotons | 2.82 / 4.46 | 3.40 / 5.12 | 4.08 / 6.15 |
| Four leptons | 4.29 / 7.95 | 5.18 / 8.96 | 6.21 / 10.75 |
| Combined | 1.71 / 2.89 | 2.11 / 3.37 | 2.53 / 4.04 |

The nominal photon calculation estimates its normalization from the two sidebands. The continuum and lepton shapes use the indicated simulation. Design months assume 10 fb⁻¹ per year. The local values treat the mass as known. The global values calibrate the entire search before injecting a 125 GeV signal. [Complete tables](discovery-summary.csv)

| Combined test | Sufficient global 50% / 90% [fb⁻¹] | Design months |
|---|---:|---:|
| Photon transfer envelope and unrestricted heavy flavour | 5.37 / 8.43 | 6.45 / 10.12 |
| Also allowing instrumental electrons | 7.50 / 11.18 | 9.00 / 13.42 |

The protected tests use their measured upper photon transfer at every mass and the observed empty heavy-flavour controls. Their false-positive bound covers repetitions of the independent auxiliary simulation and collision data together. Their power is computed for nominal prompt signal and backgrounds, with zero instrumental and heavy-flavour yields. At 125 GeV the instrumental electron upper rate is 1.102 fb in the three flavour windows, conditional on the GEM jet-to-electron transfer, the two visible momentum assignments and the range of pair correlations. The source Monte Carlo variation and its covariance are tabulated separately. [Joint calculation](simultaneous.json) · [Muon and conversion opportunities](instrumental-sweep.json)

The mock calendar uses 4 July and 13 December of 2003–2006 with a 16-day analysis lag. Every scheduled examination uses the accumulated collision data. The false-positive probability is controlled jointly over all 1,288 mass and calendar opportunities. The table gives the first projected seminar at which the probability of identifying the true mass reaches the indicated value. The 2006 exposure repeats the 2005 daily activity pattern at design luminosity.

| Schedule, allowing instrumental electrons | 50% discovery | 90% discovery |
|---|---|---|
| LHC-like | 2005-12-13 | 2006-07-04 |
| Slower SSC | 2006-07-04 | 2006-12-13 |

[Scheduled announcement probabilities](scheduled-looks.json) · [Discovery power with background uncertainties](uncertainty-power.pdf) · [Nominal discovery-power and local-probability curves](sideband-discovery-probability.pdf)

Reproduce the estimates from the repository root with the following command.

~~~sh
python3 discovery/historical/reach/prefix_replay.py --full-quarks --jobs 4 --output /tmp/ssc-full-quark-check
~~~
