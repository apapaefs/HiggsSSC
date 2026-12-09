# Combined discovery reach with independently generated electroweak four-lepton plus two-jet events

This comparison replaces the three importance-weighted electroweak four-lepton plus two-jet mass spectra with samples generated directly for each electroweak final state. The inclusive diphoton search covers 80–160 GeV and the four-lepton search covers 110–160 GeV. The two channels test the same mass in 0.5 GeV steps. The injected Higgs mass is 125 GeV. A design year corresponds to 10 fb⁻¹.

| Global 5σ discovery probability | Previous weighted [fb⁻¹] | Independent native [fb⁻¹] | Native design months | Change [fb⁻¹] |
|---|---:|---:|---:|---:|
| 50% | 2.1119 | 2.1173 | 2.541 | +0.0054 |
| 90% | 3.3799 | 3.3688 | 4.043 | −0.0111 |

For a known 125 GeV mass, the independent templates give 1.7068 and 2.8866 fb⁻¹ at 50% and 90% discovery probability. At the two global luminosities, fresh signal-plus-background experiments give 50.09 ± 0.25% and 90.05 ± 0.15%. Independent conditional-excursion calculations give global null probabilities of (2.852 ± 0.007) × 10⁻⁷ and (2.838 ± 0.007) × 10⁻⁷, respectively. [Nominal local and global fits](combined-sideband-scan.json) · [Independent global tail](independent-tail.json)

## Four-lepton peak

| Generated electroweak flavour | Weighted peak [fb] | Native peak [fb] | Native peak sources |
|---|---:|---:|---:|
| 4e | 0.0000933 ± 0.0000161 | 0.0000712 ± 0.0000254 | 24 |
| 4μ | 0.0001469 ± 0.0000232 | 0.0000498 ± 0.0000192 | 27 |
| 2e2μ | 0.0004088 ± 0.0001404 | 0 | 0 |
| Total | 0.0006489 ± 0.0001432 | 0.0001210 ± 0.0000318 | 51 |

The errors in this table are source Monte Carlo standard errors. The empty mixed sample accounts for 77% of the difference in selected electroweak rate. Summing all four-lepton backgrounds in the fit windows gives 0.138250 fb with weighting and 0.137722 fb with the native input. Every native sign enters this sum. The negative hard events in the same-flavour samples yield zero detector candidates in 100–170 GeV. The historical nonnegative projection of the total background changes the 125 GeV window rate only by numerical roundoff. [Rate, covariance and fit comparison](comparison.json) · [Native samples and detector reconstruction](../../fourlepton_controls/direct-20261208/README.md)

The diphoton likelihood uses the counts in the signal window and two mass sidebands. The four-lepton count combines the three exclusive flavours, each with its own mass resolution. Discovery power is the probability that a signal-plus-background experiment crosses the one-sided global 5σ threshold at the stated exposure. The nominal comparison conditions on the estimated background shapes and takes the heavy-flavour and instrumental four-lepton yields to be zero, as in the published weighted fit. [Published weighted reference and separate background-uncertainty studies](../full-qq-weighted-ew/README.md)

At a tested mass of 125 GeV the four-lepton counting intervals are 123–127 GeV in 4e and 122.5–127.5 GeV in both 4μ and 2e2μ. The separate generator-level cross-section comparison uses true four-lepton masses of 116–134 GeV and precedes detector selection. [Independent generator comparison](../../fourlepton_controls/direct-20261208/truth.json)

## Reproduction

Run the comparison from the repository root.

```sh
python3 discovery/historical/reach/direct_ew.py --output /tmp/ssc-direct-ew
```

The command verifies the archived weighted fit fingerprint, the diphoton signal and background bins, the four-lepton signal and scan windows, the five other prompt processes and the control samples. It uses the original 20,000-toy calibration and seed, independent 40,000-toy null and power checks, and a second global null estimate based on 15,000 conditional excursions per crossing. The outputs include the fixed-mass and global luminosities, design months, Monte Carlo errors on the achieved power and false-positive probability, and SHA-256 fingerprints for the comparison. The cell-by-cell envelope check tests whether the earlier finite family of background models already covers the new four-lepton template.

## Common threshold for alternative background spectra

The common-threshold calculation tests the published discovery statistic at its two quoted exposures. It pairs each of the 21 diphoton shapes with the new lepton template, estimates the global false-positive probability for each pair and measures discovery power under the new nominal template. Simultaneous upper Monte Carlo bounds allow for all 42 null checks.

| Exposure [fb⁻¹] | Design months | Measured native discovery probability | Calibration |
|---|---:|---:|---|
| 2.7963 | 3.356 | 49.953 ± 0.099% | Published threshold |
| 4.5655 | 5.479 | 89.741 ± 0.060% | Published threshold |
| 4.6200 | 5.544 | 90.467 ± 0.058% | New common threshold at this exposure |

Each power measurement uses 256,000 signal-plus-background experiments. The corresponding weighted powers at the first two exposures are 49.878 ± 0.099% and 89.798 ± 0.060%. At 4.62 fb⁻¹ the calibration uses a lepton rate in each cell at least as large as every previous electroweak alternative and the native template. The maximum measured null probability among the 21 photon alternatives is (2.669 ± 0.011) × 10⁻⁷. Its simultaneous upper Monte Carlo bound is 2.698 × 10⁻⁷, below the one-sided 5σ threshold of 2.867 × 10⁻⁷. This exposure is sufficient for 90% power under the stated inputs. [Common-threshold calibrations and validation](common-threshold.json)

This finite family adds the central native spectrum to the eleven published electroweak alternatives. The source uncertainty on the native rate describes its finite simulated sample. The errors on discovery power and false-positive probability describe the separate simulation of repeated collider experiments.

The comparison repeats the nominal fits with two additional seeds, 871301 and 971301. Across the three calibrations the native 50% exposure ranges from 2.106 to 2.117 fb⁻¹ and the native 90% exposure from 3.351 to 3.369 fb⁻¹. The corresponding weighted ranges are 2.104–2.112 and 3.357–3.380 fb⁻¹. The small changes in the combined discovery exposure are comparable to this numerical variation. [Three-seed comparison](calibration-repeats.json)

## Electroweak rate and shape uncertainties

The electroweak stress tests repeat the combined scan after replacing the fresh same-flavour MadEvent chart integrals with their pilot values on the same hard events and showers. Two further fits move the native spectrum up and down along the source covariance projected onto the three 125 GeV windows. Each move corresponds to one source standard error before enforcing nonnegative electroweak bins. These tests probe chart normalization and the statistical weight of the events near the Higgs mass.

One 4μ chart, G2244.008, dominates the formal integration-error estimate for the selected peak. Its hard cross section is 0.000065689 fb, with a reported integration standard error of 0.000431 fb. It contributes 0.00001414 fb in the peak. Two fits vary its normalization between zero and the central value plus that error while keeping the actual reconstructed mass distribution of its accepted sources.

| Change to native spectrum | Global 50% [fb⁻¹] | Global 90% [fb⁻¹] |
|---|---:|---:|
| Source uncertainty toward lower peak rate | 2.1138 | 3.3661 |
| Source uncertainty toward higher peak rate | 2.1158 | 3.3568 |
| Pilot chart normalization on the same events | 2.1145 | 3.3422 |
| G2244.008 set to zero | 2.1077 | 3.3735 |
| G2244.008 increased by its formal integration error | 2.1112 | 3.3866 |

At fixed mass, increasing G2244.008 by its formal integration error raises the required luminosity by 0.00020 and 0.00026 fb⁻¹ at 50% and 90% power. The source-counting uncertainty and this integration diagnostic both arise from the same simulation. They are reported separately. [Chart and source-covariance stress fits](chart-and-peak-stress.json)

All 2,500 unweighted mixed-flavour events were reconstructed, and none produced a candidate in the 125 GeV windows. For zero successes in 2,500 independent events the exact one-sided 95% upper probability is $1-0.05^{1/2500}$. Each event has at most unit detector efficiency. Multiplying this probability by the 2.290036 fb hard cross section gives an upper selected rate of 0.0027425 fb, conditional on that cross section. The fixed-mass calculation repeats the exact combined photon-sideband and four-lepton counting test at this upper rate.

At that upper rate the fixed-mass luminosities are 1.7126 and 2.8940 fb⁻¹, increases of 0.0058 and 0.0074 fb⁻¹.

Two individual same-flavour integration charts have poorly determined rates in the initial integration. The chart check allows their whole positive hard rate to enter any tested window, with other backgrounds fixed. It calibrates a local rejection threshold at the largest allowed background and evaluates power at the smallest allowed background. All targeted hard records have positive weights. The largest positive-to-signed integral ratio among the repeat seeds provides a small additional allowance for the negative part of the integration. Dividing the one-sided target probability by 161 before calibrating the 125 GeV test gives a sufficient exposure for a search over all tested masses, regardless of where events from the two charts reconstruct. Compare this number with the nominal 161-test bound calculated in the same way. The initial chart integrals and the independent repeats give separate stress endpoints. The latter uses the mean of four seeds plus 2.353 times the larger of the integration error on the mean and the between-seed standard error. Each bound is conditional on the hard rates and sign allowances assigned to these charts.

The repeated-integral stress allows 0.003004 fb from these two charts in any window. The sufficient exposures become 2.385 and 3.751 fb⁻¹, compared with 2.374 and 3.737 fb⁻¹ for the nominal 161-test bound. Using the two original chart integrals allows 0.005076 fb in any window and gives 2.393 and 3.761 fb⁻¹. The calibrated diphoton-only search, which uses no four-lepton background inputs, gives 3.40 and 5.12 fb⁻¹. [Chart acceptance bounds and signed-source audit](chart-acceptance-bound.json)
