# Historical selection with the audited quark continuum samples

This benchmark uses the first 200,000 showers in each of the three quark-initiated four-lepton continua, with a separate signed-weight normalization for each prefix. It includes the full available seven-mode signal samples, the gluon-initiated continuum and the reconstructed ttZ, WWZ, WZZ and two disjoint ZZZ decays. The five prompt samples are fixed in this directory. The non-Higgs electroweak four-lepton plus two-jet contributions are outside this benchmark. Diphotons use all simulated continuum, fake and rare components. [Four-lepton source record](../../fourlepton/archive-prefix200k.json) · [Rare prompt source record](prompt.json)

| Historical-selection search | Fixed-mass 50% / 90% [fb⁻¹] | Mass scan 50% / 90% [fb⁻¹] | Mass scan 50% / 90% [design months] |
|---|---:|---:|---:|
| Diphotons | 2.82 / 4.46 | 3.40 / 5.12 | 4.08 / 6.15 |
| Four leptons | 4.83 / 8.58 | 5.26 / 9.07 | 6.32 / 10.89 |
| Combined | 1.73 / 2.91 | 2.12 / 3.38 | 2.55 / 4.06 |

The table gives the probability of crossing a one-sided five-standard-deviation threshold at one analysis of the indicated luminosity. The photon background normalization is estimated locally from the sidebands. The photon transfer and the four-lepton background shape and yield use their nominal predictions. Negative signed fine bins are projected to physical Poisson means. Design months assume 10 fb⁻¹/year. [Tabulated search results](discovery-summary.csv) · [Expected local probability and discovery power](sideband-discovery-probability.pdf) · [Independent rare-tail check](independent-tail.json)

## Joint background uncertainties

The independent photon-sideband checks span 161 masses. Around 85.5 GeV the nominal held-out closure error can reach 1.50 reference Higgs yields. At 125 GeV the largest nominal value is below 0.15. We protect each mass against the measured shape discrepancy, the source Monte Carlo transfer error, the quark and gluon jet-mixture variations and the GEM fake stress. For covariance between the isolation and continuum simulations we use the sum of their marginal errors. A fraction inside the specified envelope is an explicit detector assumption.

Three independent heavy-flavour samples have zero tight candidates throughout the search. For each hypothesized rate we include the probability of the three observed empty samples when setting the rejection boundary. We maximize the null probability of each four-lepton count over the unknown heavy-flavour contribution. For each total photon count the resulting joint rejection probability is at most the local threshold. Assigning equal false-positive probability to the tested masses controls the complete mass scan. The calculated chance of identifying the true mass is a lower bound on discovery anywhere in that scan.

| Assumptions in the combined test | Sufficient global 50% / 90% [fb⁻¹] | Design months |
|---|---:|---:|
| Photon transfer envelope and arbitrary heavy-flavour rate | 5.38 / 8.44 | 6.45 / 10.13 |
| Also allow the GEM electron fake envelope | 7.50 / 11.18 | 9.00 / 13.42 |
| Additional adverse shift of one MC standard error in peak signal and background | 8.02 / 11.95 | 9.62 / 14.34 |

Power in these calculations uses nominal prompt backgrounds and zero heavy-flavour and instrumental contributions. The null can contain a signal-shaped lepton excess. The electron envelope takes the larger source prediction plus one source standard error across the tabulated visible fraction and pair-correlation assignments. We sum the three maxima for Z+light/charm jets, WZ+jets and Zγ. At 125 GeV this permits an extra 1.102 fb in the actual lepton windows. The number assumes the GEM 40 GeV quark-to-electron transfer applies to the selected sample. Muon fake rates and conversions in detector material lack an independent calibration here. [Complete joint tests, source covariances, per-mass signal and background](simultaneous.json) · [Sparse heavy-flavour controls](../../fourlepton/hf.json) · [Electron fake inputs](../../fourlepton_controls/fake-shapes.json)

For the finite-MC stress test, the photon signal shifts by its peak standard error, with the photon sideband shift given by their source covariance. The photon continuum changes by a common normalization whose magnitude is its peak standard error. Source-level correlations across the three lepton flavours enter the lepton signal and prompt background variances. Moving both signal rates down and both background rates up gives the third row. Moving the rates in the other direction gives 7.03 and 10.49 fb⁻¹ in the electron-envelope test. The exercise tests rate shifts and their sideband leakage. It assigns no probability interval to the unmeasured detector effects or to arbitrary changes of fine mass shape. [Peak covariance calculation](../peak_statistics.py)

With an upper rate of 1.648 fb in the combined flavour windows, instrumental backgrounds could account for the entire four-lepton signal in this counting test. This leaves 0.546 fb above the electron envelope. The full-visible-momentum Z+light/charm sample has (1.60 ± 0.32) × 10⁵ fb of charge-compatible opportunities for two jets to appear as muons. Its upper yield could reach the 0.546 fb gap for a joint per-assignment fake probability of 3.42 × 10⁻⁶, corresponding to a single-jet probability of 0.185% for independent fakes. The two-distinct-photon contribution in WZ+jets has 14.8 ± 6.4 fb before identification. It would require at least a 3.69% joint probability for the two photons to appear as two electrons. There are 32 independent source events in the first example and six in the second. The opportunity counts can contain overlapping assignments, so an upper yield reaching this magnitude does not establish the actual yield. Unobserved assignments in these finite samples also lack a positive lower bound. [Rate-cap sweep, individual transfer coefficients and MC errors](instrumental-sweep.json)

The uncertainty curves show the probability of identifying the true mass with each protected test. These curves lower-bound discovery at any mass in the scan. The points show the calibrated global probability under the nominal spectra. [Discovery probability versus luminosity](uncertainty-power.pdf) · [Numerical curves](uncertainty-power.csv)

## Discovery seminars

We consider 4 July and 13 December in every year from 2003 through 2006, using data frozen 16 days earlier. Every examination uses all earlier collision data and the same three background control observations. The repeated search reserves the one-sided five-standard-deviation false-positive probability across all 1,288 mass and time combinations. The 90,000 injected experiments give the rates of crossing the true-mass decision boundary by each date. With the photon, heavy-flavour and instrumental envelopes, the LHC-like history passes 50% by December 2005 and 90% by July 2006. The slower SSC history passes these probabilities by July and December 2006. For 2006 we repeat the 2005 daily activity pattern at 10 fb⁻¹ for the year. [Announcement probabilities and Monte Carlo errors](scheduled-looks.json)

## Reproduction

From the repository root, run the following to verify the shipped search files.

~~~sh
python3 discovery/historical/reach/prefix_replay.py --verify
~~~

To regenerate them in a fresh output directory, run the following.

~~~sh
python3 discovery/historical/reach/prefix_replay.py --jobs 4 --output /tmp/ssc-reach-prefix
~~~

The input prefix and the five rare prompt snapshots are explicitly selected by this command. The full production suite uses the complete quark archive and the eight disjoint rare prompt contributions by default. [Full production driver](../reproduce.py)
