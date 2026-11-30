# LHC benchmarks for the SSC discovery study

[Independent 14 TeV generation, cone-isolated continuum and held-out detector tests](atlas14/README.md)

Run from the repository root with the discovery Python requirements installed.

```bash
python3 discovery/historical/lhc/benchmarks.py --output-dir /tmp/ssc-lhc-benchmarks
```

This writes [all comparisons](results.json), the [jet-fake comparison](jet-fakes.pdf) and the [CMS Open Data mass spectra](fourlepton-open.pdf). The public-table likelihoods and the hard-event study answer different questions. They can be reproduced independently.

## Diphoton composition in collision data

We digitised the three cumulative sets of vector markers in Figure 3 of ATLAS-CONF-2012-091. Subtracting the cumulative series gives three exclusive components in 1 GeV bins. ATLAS groups the small dielectron background with genuine diphotons in this figure. The total of the top series agrees within 0.2% with the separate observed counts of 23,788 and 35,271. The integrated dijet fractions agree with the measured 1.8 ± 0.5% and 2.6 ± 0.5% quoted for that version of the analysis. ATLAS subsequently quoted approximately 74%, 22%, 3% and 1% for genuine photons, photon–jet, dijet and dielectron in the discovery paper. The conference note and publication use slightly different 8 TeV event totals. Binwise covariance of the measured decomposition was unavailable in these sources. [ATLAS conference note, §§4–5, Table 1 and Fig. 3](https://inspirehep.net/files/36b6003c36572a991298b29c8d0f6633) · [ATLAS discovery paper, §5.2](https://arxiv.org/pdf/1207.7214#page=9)

| Dijet fraction | 100–160 GeV | 120–130 GeV |
|---|---:|---:|
| ATLAS data, 7 TeV | 1.76% | 1.54% |
| ATLAS data, 8 TeV | 2.54% | 2.37% |
| SSC shower samples, 40 TeV | 31.75 ± 0.06% | 31.61 ± 0.11% |

The SSC uncertainties in the table are Monte Carlo standard errors, in percentage points, calculated with the event-grouped mass-bin covariance. Matching the mass window changes the SSC fraction by 0.14 percentage points. The SSC default assigns the higher GEM quark fake probability to both jets. At the LHC, photon candidates had leading and subleading transverse energies above 40 and 30 GeV, tight shower identification and less than 4 GeV of isolation energy in a cone of radius 0.4. ATLAS used different identification algorithms at 7 and 8 TeV. These differences matter when translating a jet rate into a fake-photon yield. [SSC response conventions](../../../hgammagamma/SSC_DETECTOR_RESPONSE.md) · [ATLAS selection](https://arxiv.org/pdf/1207.7214#page=8)

The extraction code reads the archived document, verifies its SHA-256, invokes Poppler and checks the axes, bin centres and integrated values. The resulting [numerical data](atlas-fig3.csv) are included, so reproducing the benchmark itself requires no network access.

```bash
curl -fL https://inspirehep.net/files/36b6003c36572a991298b29c8d0f6633 -o /tmp/atlas-conf-2012-091.pdf
python3 discovery/historical/lhc/extract_atlas.py /tmp/atlas-conf-2012-091.pdf --output /tmp/atlas-fig3.csv
cmp /tmp/atlas-fig3.csv discovery/historical/lhc/atlas-fig3.csv
```

## Isolate energy, photon thresholds and jet flavour

We generated 2.88 million hard events with PYTHIA 8.318, divided equally among 7, 8 and 40 TeV, direct diphotons including the gluon box, prompt photon plus parton, QCD dijets and dielectrons from neutral-current Drell–Yan. Each process and energy has eight independent replicas of 30,000 events, stored as [per-replica binned cross sections](born-transfer.npz). Each uses the Monash tune's internal PDF set 13, a 100–160 GeV hard mass interval and a transverse-momentum generation cut of 18 GeV for 2→2 scattering. The generated cross section includes the requested dielectron decay. We apply either the ATLAS or SSC photon kinematic thresholds and fiducial gaps to the outgoing particles. The two fake prescriptions use the same GEM probabilities. For the dijet term we can assign both jets the quark rate, or use the two outgoing parton flavours. We use a product for the joint probability. This isolates the partonic luminosities, phase space and flavour dependence. Photon fragmentation, shower radiation, migration and detector identification require separate checks. [PYTHIA generator](https://pythia.org/) · [GEM efficiencies as implemented](../../../hgammagamma/SSC_DETECTOR_RESPONSE.md#jet-to-photon-fakes)

| Dijet fraction at 100–160 GeV | 7 TeV | 8 TeV | 40 TeV |
|---|---:|---:|---:|
| ATLAS kinematics, outgoing parton flavours | 5.97% | 6.19% | 7.35% |
| SSC kinematics, outgoing parton flavours | 13.90% | 14.24% | 15.76% |
| SSC kinematics, both jets assigned quark rate | 46.55% | 47.68% | 54.80% |

In this hard-scattering calculation, changing the energy from 8 to 40 TeV at fixed ATLAS kinematics raises the dijet fraction by about 1.2 percentage points. Moving from ATLAS to SSC photon kinematics at 40 TeV raises it by 8.4 points. Assigning both jets the quark fake rate raises it by a further 39 points. These changes describe this calculation only. In particular, the 54.80% result at parton level differs substantially from the 31.75% in showered SSC events. Substituting the Born-level weights in the discovery likelihood would require independent validation.

As a separate LHC-only extrapolation, we set one multiplier on the photon–jet contribution and one on dijets to reproduce the 7 TeV 100–160 GeV data relative to prompt plus dielectron. Holding these fixed gives a dijet fraction of **1.83% at 8 TeV**, compared with **2.54%** in the figure. In 120–130 GeV the prediction is 1.78%, compared with 2.37%. The note quotes a 0.5 percentage point error on each full-range dijet fraction. The comparison receives uncertainty from both the calibration and validation measurements, and their covariance is unpublished. We do not apply the fitted ATLAS weights to GEM. The JSON gives the independent-generator error on each ratio prediction via a leave-one-replica-out calculation.

The optional generator rerun requires the pinned official PYTHIA wheel. The default benchmark reads the compact results.

```bash
python3 -m venv /tmp/ssc-lhc-pythia
/tmp/ssc-lhc-pythia/bin/pip install numpy pythia8mc==8.318.3
/tmp/ssc-lhc-pythia/bin/python discovery/historical/lhc/born_transfer.py --output /tmp/born-transfer.npz
```

## Expected sensitivity in the design studies and Run 1

* **ATLAS design, 14 TeV.** In the inclusive ±1.4σ diphoton window, Table 17 gives 25.4 fb of signal and 947 fb of background at 120 GeV. At 10 fb⁻¹, its counting prescription returns **2.610σ** versus **2.6σ** in Table 18. The independent 130 and 140 GeV arithmetic checks return **2.774σ** and **2.471σ**, versus 2.8 and 2.5. For four leptons at 30 fb⁻¹, the aggregate Table 10 rates give known-background Asimov values **2.92, 7.11 and 11.55σ** at 120, 130 and 140 GeV. The published count values are 2.8, 7.1 and 11.5σ and the mass fits give 2.6, 6.0 and 10.9σ. The calculation follows the table's treatment of the upper limit on the top background. These comparisons reconstruct significance from ATLAS's own selected cross sections. Independent validation of those efficiencies, resolution functions and background spectra requires detector-level inputs. [ATLAS design study, diphoton Tables 5, 17 and 18 and four-lepton Tables 10 and 14](https://cds.cern.ch/record/1159618/files/Higgs%20Boson%20%28p1197%29.pdf)
* **CMS design, 14 TeV.** At 120 GeV, combining the TDR's tabulated 97.5 fb production-times-branching rate, window efficiencies and six background densities gives **351 signal and 7,120 background events** at 20 fb⁻¹ in the two-GeV window. CMS rounded these to about 350 and 7,000. Minimizing our median fixed-mass counting estimate over the four tabulated widths gives **29.4 fb⁻¹** with known background and **44.4 fb⁻¹** when its background is constrained by the published fit and sideband errors. CMS obtained **27.4 and 48.7 fb⁻¹** with window optimization and simulated experiments. Its twelve-category analysis with uncertainties gave **22.8 fb⁻¹**, and its separately optimized event-by-event analysis **7.7 fb⁻¹**. [CMS TDR, Tables 2.1, 2.4, 2.5 and 2.7](https://cds.cern.ch/record/942733/files/lhcc-2006-021.pdf#page=46) · [Reconstruction for all four windows](cms-design.json)
* **CMS Run 1 diphotons.** We used each category's 125 GeV accepted signal yield, mass resolution and measured local background density from Table 2, preserving 5.1 fb⁻¹ at 7 TeV and 5.3 fb⁻¹ at 8 TeV separately. With a Gaussian of width σeff, an independently known, flat local background and a fixed signal mass, the binned Poisson Asimov statistic gives **2.45σ** with categories merged within each year and **3.13σ** with categories separate. The relative gain is 28%. Using FWHM/2.35 instead gives 2.68 and 3.41σ. CMS quotes **2.8σ** for diphotons, **3.8σ** for four leptons and **4.7σ** for their combination at 125.5 GeV. Our category calculation uses Table 2 at 125 GeV. The widths, continuum profiling, systematic correlations and four-lepton kinematic discriminant in the full CMS fit affect the comparison. [CMS Tables 2, 3 and 6](https://cms-results.web.cern.ch/cms-results/public-results/publications/HIG-12-028/)
* **Four-lepton backgrounds in data.** In 120–130 GeV, ATLAS Table 3 gives reducible backgrounds of **0.13 ± 0.04, 1.27 ± 0.19 and 1.09 ± 0.20** for 4μ, mixed flavour and 4e, respectively, and continuum backgrounds of 1.12, 0.80 and 0.44 events. These are source values for a flavour-resolved validation. The existing 13 TeV SSC-project validation measures CMS-like particle-level signal acceptance across five production modes. It does not measure detector-level reducible backgrounds in these Run 1 bins. [ATLAS Table 3](https://arxiv.org/pdf/1207.7214#page=8) · [13 TeV acceptance study](../../../docs/FOURLEPTON_CMS_V3_VALIDATION.md)

## Cross-check with reconstructed CMS Open Data spectra

We also ran the analysis using independently published histograms from the CMS four-lepton open-data example, including 2011 and 2012 collision data and fully simulated samples passing a simplified CMS selection. With the example's own exposures of 2.33 fb⁻¹ at 7 TeV and 11.58 fb⁻¹ at 8 TeV, the 110–160 GeV window contains 6, 12 and 15 observed events in 4e, 4μ and 2e2μ. Summing Higgs, ZZ, Drell–Yan and top gives 6.03, 11.03 and 15.57. We publish the [three mass spectra](fourlepton-open.pdf) and the [per-energy rates, statistical variances and data counts](cms-opendata.json). [CMS Open Data record 5500](https://opendata.cern.ch/record/5500)

We separately scale the two simulated years to the 5.1 and 5.3 fb⁻¹ discovery-paper exposures. Each cell shows the open-example prediction followed by CMS Table 3 in the same mass interval.

| Flavour | Higgs | ZZ continuum | Drell–Yan plus top / CMS data-driven Z+X |
|---|---:|---:|---:|
| 4e | 1.46 / 1.36 | 3.03 / 2.70 | 0.39 / 1.2 |
| 4μ | 2.46 / 2.74 | 5.84 / 5.70 | 0 / 0.9 |
| 2e2μ | 3.37 / 3.44 | 8.14 / 7.20 | 0.85 / 2.3 |

The Monte Carlo reducible contribution is sparse and incomplete. Its sum is 1.24 events compared with 4.4 in the CMS data-driven estimate. The zero simulated entry in 4μ supplies no upper bound on the full Z+X component. Using only the public 3 GeV mass bins spanning 109–160 GeV, the separate-flavour, separate-energy known-background Asimov fit gives **2.98σ** in four leptons. With the effective-width diphoton model it gives **4.32σ** combined. The CMS discriminant also uses the decay kinematics and its likelihood includes experimental uncertainties. The individual discrepancies (3.13 vs 2.8σ in diphotons, 2.98 vs 3.8σ in four leptons) partly cancel in the combination. This constitutes an approximate expected-sensitivity check with a 125 GeV injection compared with CMS's 125.5 GeV tabulation. [CMS Table 3 and Table 6](https://cms-results.web.cern.ch/cms-results/public-results/publications/HIG-12-028/)

To recreate the compact open-data input, unpack the [pinned example archive](https://codeload.github.com/cms-opendata-analyses/HiggsExample20112012/tar.gz/c05c526a6b75e6963ea2d75cf2fde49c2cf416ed) and pass its directory to `python3 discovery/historical/lhc/cms_open_data.py EXAMPLE_DIRECTORY --output /tmp/cms-opendata.json` with PyROOT installed. Source hashes are recorded for every input ROOT file. MC rates use the cross sections, normalisations, flavour samples and scale factors from the example's Level 2 macro. The 3 GeV spectra and 110–160 GeV integrals use separately booked native histograms with bin edges matching each comparison.

## ATLAS discovery-window flavour check

ATLAS Table 2 gives the all-mass reducible estimates separately at 7 and 8 TeV. We calibrate a single window fraction on the four-muon sample, 0.13 / (0.32 + 0.54) = 0.151. Applying it to the two electron-containing channels gives 1.23 mixed and 1.06 four-electron events in 120–130 GeV. The corresponding Table 3 estimates were 1.27 ± 0.19 and 1.09 ± 0.20. Both predictions use ATLAS's data-driven all-mass normalization. These are held-out flavour tests of the mass-window transfer. The number of events in the four-muon calibration and the unpublished covariance between the all-mass and peak estimates limit their precision. [ATLAS discovery paper, Tables 2 and 3](https://arxiv.org/pdf/1207.7214#page=6)

For the irreducible continuum we extract the Higgs and ZZ counts from the same 120–130 GeV bins in the archived CMS open-data simulations. We form the ratio of their yields using 4.8 and 5.8 fb⁻¹ separately at the two energies. Multiplying each ratio by the published ATLAS signal yield in that flavour gives 1.18, 1.30 and 0.45 continuum events in the four-muon, mixed and four-electron channels, against ATLAS's 1.12, 0.80 and 0.44. The mixed-flavour transfer overshoots by 63%. The ratio depends on how the two experiments select off-shell dileptons, on their lepton efficiencies and on the simulation's production mixture. This comparison cannot isolate their individual effects. The ledger gives the MC errors and the propagated ATLAS signal-normalization error separately. [Cross-check inputs and outputs](atlas-run1-fourlepton.json) · [CMS educational simulation](https://opendata.cern.ch/record/5500)

Run `python3 discovery/historical/lhc/atlas_run1_4l.py --output /tmp/atlas-run1-flavours.json` for the calculation. Add `--cms-example /path/to/HiggsExample20112012` for a fresh extraction from the hash-verified ROOT histograms.
