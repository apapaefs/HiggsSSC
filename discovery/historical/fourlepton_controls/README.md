# Additional four-lepton backgrounds at 40 TeV

The released four-lepton calculation includes eight additional prompt processes and three instrumental control samples at 40 TeV. Five prompt processes and the three controls have 2,500 positive-weight hard events each, generated directly with MadGraph5_aMC 3.5.15 and `nn23lo1`. For electroweak production of four leptons and two jets we use the complete non-Higgs tree amplitudes and 50,010 independently labelled shower sources across the three decay flavours. All pass through the same Herwig/HwSim and GEM selection as the signal. The hard cross sections include the specified decays. [Complete weighted prompt spectra and covariances](spectra-importance.json) · [Five direct prompt samples and the loose controls](spectra.json) · [Direct process definitions, seeds and generator cuts](generate.py)

| Sample | Hard final state and scope |
|---|---|
| Top pair plus Z | Both top quarks decay to bW. The two W bosons decay to eν or μν and the Z to ee or μμ. |
| WWZ, WZZ, ZZZ | Direct charged e/μ decays of the W and Z bosons. A second ZZZ sample includes two charged-lepton pairs and one invisible Z decaying to any of the three neutrino flavours. |
| Electroweak four leptons plus two jets | Separate 4e, mixed and 4μ matrix elements at QCD order zero. All diagrams through photons or Z bosons, including identical-lepton exchange, enter at this order after removing Higgs diagrams. Jets contain u, d, s, c, antiquarks or gluons. The generator requires two resolved jets with transverse momenta above 10 GeV, pseudorapidity within 5 and separation above 0.4. |
| WZ plus one jet | Three generator-level charged leptons. The shower can produce an additional lepton. Jet and photon probes test instrumental backgrounds. |
| Neutral-current dileptons plus two light/charm jets | Two charged leptons and two resolved jets at QCD order two. Events with charm partons and particles produced in the shower can give additional real leptons. The same events provide light-jet and charm-jet misidentification opportunities. |
| Neutral-current dileptons plus one photon | Two charged leptons with an explicit real photon. We count photons that could supply one conversion electron together with another lepton or another probe. |

The additional prompt spectra include the first three rows. In the electroweak four-lepton plus two-jet amplitude, a hadronic W or Z may give the two jets in association with two charged-lepton pairs. Those resonances and their interference with the other electroweak diagrams enter once. The separately generated WWZ, WZZ and ZZZ processes contain only leptonic or invisible boson decays. The quark-initiated neutral-current continuum through NLO QCD, the loop-induced gluon continuum and the tree-level pure-electroweak two-jet term enter at different coupling orders. Mixed QCD–electroweak interference, initial-state bottom and photon contributions, tau feed-down, single top and processes outside the stated decay modes require separate calculations. The shower produces leptons from heavy hadrons. Instrumental WZ, dilepton+jets and dilepton+photon control opportunities have overlapping radiation and heavy flavour. Converting these to one background prediction requires exclusive truth definitions and calibrated transfer factors.

## Rates, Monte Carlo errors and upper limits

The 420 cells index each 0.5 GeV bin from 100 to 170 GeV in 4e, 4μ and mixed flavour, in that order. Multiplying the sum of detector response probabilities by the hard cross section divided by the number of generated sources gives the rate in fb. We add the two-bin products from each source before summing over events, including between flavours. The stored covariance uses the uncentred sum of these products, appropriate for the Poisson MC convention. The same computation for 110–160 and 120–130 GeV gives the Monte Carlo standard error on each integrated yield.

For the five direct, unweighted rare processes we count hard events with any potential selected outcome. Each contributes a total response probability at most one. A one-sided binomial Clopper–Pearson bound on the probability of a candidate therefore bounds the mean accepted fraction. We use a Bonferroni allocation among these five processes and add their upper rates. This bound covers finite hard-event and detector-smearing statistics at the generated hard cross sections, separately in each window. The electroweak two-jet integrals carry their own event-weight and hard-rate uncertainties. [Historical four-lepton selection and separate bottom/top controls](../fourlepton/README.md)

## Loose-lepton and conversion controls

The loose selection relaxes the scalar transverse energy in the isolation cone from 5 to 10 GeV. For each event we choose the best opposite-sign, same-flavour pairing through the historical mass cuts and count configurations with exactly one or two leptons failing tight isolation. Rates for these configurations, labelled `3P1F` and `2P2F`, include the nominal lepton-identification and trigger weights. They probe the isolation of real final-state leptons in the simulation. An experimental loose-to-tight extrapolation also needs independently measured transfer factors in lepton flavour, transverse momentum and pseudorapidity. [CMS four-lepton background procedure, §7](https://arxiv.org/pdf/2103.04956#page=15)

We separately test a jet reconstructed as an electron (`je`) or muon (`jmu`), and a photon reconstructed as a single conversion electron (`ge`). The candidate carries either half or all of the parent object's transverse momentum and its direction. We enumerate both charge assignments and require two or three true isolated leptons plus one or two distinct, geometrically separated probes. This gives coefficients in fb *before* any misidentification probability. The union bound allows coefficients to be multiplied by an upper probability for the individual charge assignments or the two probes jointly. For two jet fakes the independent and maximally correlated cases use the square and first power of the single-jet probability, respectively. A photon yielding two resolved electron tracks from the same conversion would require a dedicated material and cluster model. In the collinear limit each track above 10 GeV also exceeds the other track's full 5 GeV isolation allowance in the implemented electron response.

GEM Table 3 reports a rejection of 123,750 for isolated 40 GeV quark jets identified as electrons. It used a cone of radius 0.45 and a 5 GeV isolation limit. We publish a conditional calculation with the reciprocal applied to every eligible jet at each specified visible fraction. The original study gives neither a uniform upper bound over our jet kinematics nor a calibrated muon misidentification or photon-conversion transfer factor. The isolated-jet illustration is therefore specific to that efficiency assumption. Instrumental terms cannot yet be given a data-constrained normalisation at 40 TeV. [GEM detector performance, Table 3](https://lss.fnal.gov/archive/other/ssc/ssc-gem-tn-93-373.pdf#page=18)

The release includes the [event-grouped control opportunities](fake-candidates.npz) and [mass spectra by flavour](fake-shapes.json). Each opportunity records the source event, sample, reconstructed mass and flavour, visible momentum fraction, control type and coefficient in fb. This preserves correlations between different assignments of the same source. Applying the 40 GeV quark jet-to-electron efficiency to Z+light/charm and WZ+jets at unit visible momentum fraction gives 0.0000293 fb in the 120–130 GeV interval for independent jets. Replacing the joint two-jet probability by the single-jet upper value gives 1.774 fb in the same interval. This large difference measures the leverage of the unknown fake correlation. The analogous Zγ contributions are available separately. Jet and conversion opportunities from this sample can overlap radiation in the other models. A physical combination requires a calibrated transfer and exclusive truth definitions.

## Reproduction

The GEM central tracker study used GEANT to obtain a factor of 100 rejection of photons as electrons and projected a factor of ten from finding the conversion partner. Its Table 2-3 gives a single-object probability of 0.001 with that veto and 0.00001 for isolated jets to fake electrons. The SDC design report used UA1's inclusive muon-background to jet spectrum ratio of 0.00005 at equal transverse momentum, before isolation. Applying a spectrum ratio as a per-jet probability at the SSC is an additional detector assumption. These are alternative historical working points. [GEM tracker §§2.3.2–2.3.3](https://lss.fnal.gov/archive/other/ssc/ssc-gem-tn-93-408.pdf#page=36) · [SDC report, printed p. 3-5](https://doi.org/10.2172/7121463)

The calculation below groups weights by original shower, tests both visible fractions and varies the joint probability from independent decisions to maximally correlated ones. With all three transfer factors and independent fakes, summing the larger rate plus one Monte Carlo error for each source gives 0.00295 fb with the projected partner veto and 0.02596 fb without it in the flavour-specific Higgs windows. In the explicitly specified mixture between independent decisions and common random numbers, a common decision in 14.1% of events would allow a rate as large as the 1.648 fb signal. The historical reports supply single-object working points for different samples. They give no measurement of this correlation. [Numerical rates by source, visible fraction and probe](tracker.json)

```bash
python3 discovery/historical/fourlepton_controls/tracker.py \
  --windows discovery/historical/reach/prefix-200k/instrumental-sweep.json \
  --output /tmp/ssc-tracker.json
python3 discovery/historical/reach/tracker_power.py \
  --joint discovery/historical/reach/full-qq-five-prompt/simultaneous.json \
  --tracker /tmp/ssc-tracker.json --output /tmp/ssc-tracker-power.json
```

The following commands use a fresh scratch directory and the project Herwig/HwSim installation on Timur. The Python environment needs NumPy and SciPy. The compact spectra suffice for the discovery calculation from an ordinary student checkout.

```sh
source /etc/profile.d/modules.sh
module load herwig/stable
source "$HOME/hep/bin/activate"
four="$PWD/discovery/historical/fourlepton"
rare="$PWD/discovery/historical/fourlepton_controls"
work="$HOME/ssc-fourlepton-rare-replica"
mkdir -p "$work"
tar xzf LTS_MG5aMC_v3.5.15.tgz -C "$work"
c++ -O2 -std=c++17 -Ihfourlepton/LOAnalysis/Code "$four/gem_cutflow.cc" -o "$work/gem_cutflow" $(root-config --cflags --libs)
c++ -O2 -std=c++17 -I"$four" -Ihfourlepton/LOAnalysis/Code "$rare/control_regions.cc" -o "$work/control_regions" $(root-config --cflags --libs)
python3 "$rare/generate.py" "$work/MG5_aMC_v3_5_15/bin/mg5_aMC" "$work/samples" --workers 5 --cores-per-job 2
python3 "$rare/reconstruct_ready.py" "$work/samples" hfourlepton/HW-template.in "$four/shower.py" "$work/gem_cutflow" "$work/control_regions" --workers 4
python3 "$rare/package.py" "$work/samples" --output "$work/spectra.json"
python3 "$rare/fake_spectra.py" pack "$work/samples" "$work/fake-candidates.npz"
python3 "$rare/fake_spectra.py" replay "$work/fake-candidates.npz" "$work/fake-shapes.json"
```

The recorded seed fixes each stage. The hard and detector input checksums audit the files used in the published run. MadGraph can emit job timestamps and initialise integration subprocesses in a different order on another system. Physics yields should agree within the specified Monte Carlo errors.

The independent fixed-order check evaluates the complete $pp\to4\ell jj$ electroweak tree amplitudes with Higgs diagrams excluded. A loose truth-level window of 116–134 GeV brackets the reconstructed 120–130 GeV region. The four hard leptons must have $p_T>6$ GeV and $|\eta|<3$. At least one pair of opposite-sign same-flavour dileptons must have a larger mass between 60 and 110 GeV and a smaller mass above 6 GeV. The generator jet and pair-separation requirements are identical to the shower campaign. In the massless hard model $4e$ and $4\mu$ have the same cross section; they have separate detector efficiencies and resolutions. The loose truth rate tests the scale of the background. Radiation and resolution can move events across its boundaries.

The numerical integration uses the MadGraph phase-space partition, subprocess PDFs and diagram symmetry factors of the full exported amplitude. Each stratum contains adjacent channel indices in the native symmetry table. A fixed uniform random sample in every stratum estimates its total with inverse selection probability. The implementation reports separate errors from sampling integration channels and from the integration of each channel. Once all channels finish, only the latter term contributes. An independent seed repeats selected channels at four times the number of grid points. Checks on the saved momenta verify the actual hard cuts independently. [Integrator](ew_fiducial.py) · [Fiducial cuts](ew_fiducial.f) · [Momentum audit](check_ew_events.py)

### Orthogonal importance-sampled EW calculation

We evaluate the complete non-Higgs electroweak $pp\to 4\ell jj$ tree-level matrix element at 40 TeV on independently generated hard phase-space points. The auxiliary process is electroweak $pp\to Hjj$, with a freely chosen scalar pole, width and decay to the selected hard leptons. Its role is numerical importance sampling. For event $i$ in proposal $a$ the target weight is $w_i=1000\,w^{\rm LHE}_{a,i}|\mathcal{M}_{\rm EW}(x_i)|^2/(N_a|\mathcal{M}_a(x_i)|^2)$ fb. Here $w^{\rm LHE}_{a,i}$ is the signed native event weight in pb and $N_a$ is the number of emitted hard events. Each of the 15 means of signed LHE weights agrees with its native hard cross section within 0.12%. Three same-flavour proposal events among the 50,010 have negative native weights. Their signs propagate through the hard and detector calculation. None yields a mass candidate in 100–170 GeV. The target matrix element includes colour interference and exchange of identical leptons. The proposal uses 20 TeV proton beams and the built-in NNPDF2.3 LO PDF. Its 60 incoming-quark/unordered-jet flavour classes also cover the direct calculation after interchanging the identical proton beams. [Matrix-element reweighting method](https://doi.org/10.1140/epjc/s10052-016-4533-7) · [Full flavour-coverage check](ew_flavour_support.py) · [Signed LHE normalisations](ew-proposal-check.json)

The central proposals cover adjacent truth intervals of 90–115, 115–135, 135–160 and 160–185 GeV. Within each interval the scalar pole is the midpoint and its width is one twentieth of the interval. The MadGraph decay-window setting is ten widths. We check the four-lepton invariant mass from every emitted event. The peak region also has an independently seeded proposal. Independent estimates in the same physical interval are averaged with weights proportional to their emitted event counts. Different intervals are added. The generator requires lepton $p_T>5$ GeV, $|\eta|<3$, the documented 4 GeV dilepton cutoff, jet $p_T>10$ GeV, $|\eta_j|<5$ and $\Delta R_{jj}>0.4$. The exclusive triboson final states and hard-quark flavours are those defined above. The high- and low-mass supplementary samples test migration from outside the nominal boundaries.

Before showering we remove the auxiliary scalar and its decay record, pass only the incoming and six outgoing non-Higgs particles, and assign the jet colour connections using the target amplitudes. For each allowed colour flow $a$ the leading-colour shower probability is proportional to $C_{aa}\sum_h|J_a(h)|^2$, where $C$ is the MadGraph colour metric and $J_a$ is its helicity amplitude in that flow. The matrix element used for the hard weight still sums over all $C_{ab}J_aJ_b^*$. The untouched and colour-instrumented kernels give identical squared amplitudes on every checked point of the first mixed- and same-flavour Higgs-region proposals. Herwig showers the continuum external state with those target colour connections. The same-flavour hard calculation uses massless electrons and muons. The two detector samples receive disjoint even and odd event identifiers, respectively, with inverse sampling-fraction normalisation. Their hard proposal integration uncertainty is common.

A small positive audit marker occupies the nominal LHE weight during the sequential Herwig run. The physical weight accompanies the event in a separate source packet. We match every showered event to its unique original marker and check the six outgoing PDG codes and four-vectors against the hard event before evaluating the GEM selections. Multiple possible identified-lepton assignments from one source contribute their sum to each bin and a correlated outer product to its covariance. Uncertainty on each common hard proposal integral is supplied separately as a one-standard-error change in every populated mass bin. For weighted Monte Carlo the effective event count is $(\sum w)^2/\sum w^2$. Sparse or empty tails require a separate assessment of the unsampled rate. The binomial count bounds used for the five unweighted rare samples do not apply to a general importance-weighted phase-space integral.

We checked 23 detector inputs derived from 15 independent proposal integrals. Herwig revisited or skipped a small number of hard events. We used each source once and showered each skipped event with a new seed. Comparing its marker, outgoing particle identities and four-momenta to the original confirms that all 50,010 sources enter. The original and repeat ROOT files are in the student release.

| Reconstructed four-lepton mass | Electroweak $4e jj$ [fb] | Electroweak $4\mu jj$ [fb] | Electroweak $2e2\mu jj$ [fb] | Electroweak sum [fb] | All eight prompt terms [fb] |
|---|---:|---:|---:|---:|---:|
| 120–130 GeV | 0.0001824 ± 0.0000264 | 0.0003038 ± 0.0000587 | 0.0006726 ± 0.0001468 | 0.001159 ± 0.000160 | 0.001544 ± 0.000387 |
| 110–160 GeV | 0.001384 ± 0.000255 | 0.02282 ± 0.01870 | 0.007137 ± 0.003702 | 0.03134 ± 0.01906 | 0.07835 ± 0.02410 |

Errors in this table come from the independent event weights. The common proposal normalisations contribute 0.0000021 and 0.000089 fb, respectively, to the electroweak sum. In 120–130 GeV there are 52.3 effective events and the single largest event supplies 11.5% of the rate. The electroweak term is 0.40% of the simulated quark-plus-gluon continuum there. Across 110–160 GeV there are only 2.70 effective events. One four-muon source has a generated mass of 155.89 GeV and a reconstructed mass of 156.9999 GeV. It contributes 0.01857 fb, or 59.3% of the electroweak scan integral. The upper sideband shape has poor precision. It requires a distinct shape test in a mass scan.

Requiring both hard jets to have $p_T>15$ or 20 GeV gives 96.1 ± 1.4% or 94.4 ± 1.5% of the 10 GeV electroweak yield in 120–130 GeV. Across 110–160 GeV the corresponding fractions are 99.5 ± 0.3% and 97.3 ± 2.0%. Each cut has its own binned rate and source covariance in `hard_jet_pt_spectra`. Jet transverse momenta below the 10 GeV generation threshold and configurations failing the generator rapidity or jet-separation cuts lie outside this prediction.

Events with a true mass outside the reconstructed window contribute 0.0000759 ± 0.0000250 fb in 120–130 GeV and 0.0000350 ± 0.0000202 fb in 110–160 GeV. None of the events generated with $65<m_{4\ell}<90$ GeV or $185<m_{4\ell}<425$ GeV entered these windows. One event from the high-mass interval enters the broader 100–170 GeV figure. The weight distribution precludes a distribution-free upper limit from zero migrations. True masses below 65 or above 425 GeV have no coverage.

### Independent hard-rate checks

For the loose 116–134 GeV truth cuts above, the importance-weighted estimate gives $0.01801\pm0.00367$ fb in mixed flavour and $0.04205\pm0.00669$ fb across the three flavours. The direct MadEvent integration with the higher-resolution grid gives $0.000740\pm0.001487$ fb and $0.00473\pm0.01100$ fb on the same cuts. Its additional errors from selection of integration channels are 0.0000134 fb and 0.0000225 fb. These pilots disagree. The importance-weighted answer and its formal one-standard-error interval do not establish an independently validated physical electroweak rate.

The higher-resolution pilot sampled 32 of 876 phase-space charts per flavour. Each of 16 strata contains 54 or 55 charts. A chart had inclusion probability $2/54$ or $2/55$ and enters with the inverse of that probability. In mixed flavour, 22 sampled charts give positive integrals, ten give zero and none gives a negative integral. Chart 814.008 alone supplies 72.4% of the central mixed-flavour result, equivalent to an effective total of 1.78 charts. In same flavour 27 are positive, five are zero and the highest-rate chart supplies 52.4%. A separate 80-chart grid at one quarter of the starting points gives $0.000367\pm0.337$ fb in mixed flavour. One chart supplies 99.87% of its quoted integration variance. The charts partition a sum over partonic subprocesses, so a dominant chart does not identify a dominant quark flavour. The direct integrations have poor coverage of the narrow truth window. The observed variance and concentration in a few charts make incomplete convergence a plausible explanation. An independent high-precision direct sample is still needed. [Selected charts, inclusion probabilities, contributions and numerical errors](ew-truth-check.json) · [Reproduce from MadEvent integration grids](ew_truth_check.py)

Both calculations use SM tree couplings, unitary gauge, the fixed-width scheme and `nn23lo1`. Their MadGraph spin and colour averages include the external symmetry factors. The same-flavour kernels include the two identical pairs and their exchange diagrams in both numerator and denominator. At 24 common phase-space points per flavour, changing the scalar pole and width from (125, 1) to (147.5, 1.25) GeV changes its squared matrix element by the expected Breit–Wigner ratio to within $1.3\times10^{-12}$. The continuum squared matrix element is unchanged to machine precision. Both native run cards use `dynamical_scale_choice=-1`. The importance weights inherit the factorisation scale for clustering the auxiliary scalar production. The direct continuum has its own process-dependent clustering. A common fixed-scale repeat, a second gauge implementation and a complete independent direct integral would test the remaining differences. [Propagator and original weight checks](ew-proposal-check.json) · [Common-momentum test](ew_proposal_check.py)

### Student replay

From the repository root the compact replay reproduces the mass and selected-observable projections, including the event covariance and shared hard normalisations.

```sh
rare=discovery/historical/fourlepton_controls
four=discovery/historical/fourlepton
python3 "$rare/importance_packet.py" replay "$rare/importance-candidates.npz" \
  "$rare/spectra.json" "$four/observables.json" /tmp/ssc-ew.json /tmp/ssc-ew-observables.json
cmp "$rare/spectra-importance.json" /tmp/ssc-ew.json
cmp "$four/observables-importance.json" /tmp/ssc-ew-observables.json
```

On Timur the full release is in `/home/shared/HiggsSSC/student-results/ssc40-historical-20261130/fourlepton`. Run `sha256sum --quiet --check SHA256SUMS-weighted-ew-v3` inside that directory. This manifest covers 426 files totalling 1,200,565,220 bytes. Its SHA-256 is `9e95ab4b0b1e4b15fefa5c9b73ee2f8ca7e5e5c5ad75592d88f8c14d29081fbe`. The `weighted-ew/proposals` directory contains each original hard sample and its cards. The `weighted-ew/accepted-inputs` directory contains each physical continuum hard event, source weight, detector input and simulation output. The compact packet and the projected spectra are under `weighted-ew/products`.

The independent numerical checks and source-sign audit are under `weighted-ew/validation`. The separate `SHA256SUMS-ew-validation-v4` manifest covers six files and 115,058 bytes, with digest `01eab82fdb68b5826f10a60e83d3cb4f0591ccee3c3ab1db958e62d9d8600a01`.

### Independent continuum generation on Timur

The original direct generation requested 2,500 unweighted events per decay flavour. The mixed-flavour run produced all 2,500. The principal four-electron and four-muon runs produced 537 and 249. Two earlier replicas produced 210 and 49, respectively. All four short runs wrote valid Les Houches files. MadGraph reported that its final unweighting step could not reach the requested count. The final algorithm lowers the reference event weight until it reaches the permitted weight-truncation limit. At that point the generated pool yielded too few events of common weight. In the principal four-electron run it skipped the second refinement because its integrated cross section had stabilised. The four-muon run refined 12 further phase-space channels and still fell short. The production wrapper checked the event count and stopped those files before the shower. [Generator and count check](generate.py) · [Original collector](collect_direct.py)

The recovery uses fresh random seeds and the native non-Higgs electroweak matrix elements for both same-flavour processes. Each has 876 integration channels. The earlier inclusive cross sections determine how much computing time each channel receives. We average independent integrations of a given channel and then sum over channels. Each hard event carries its share of its channel's cross section in the statistical analysis. For a selection with event weights $w_i$, the effective event count is $(\sum_i w_i)^2/\sum_i w_i^2$. We report this separately for inclusive and selected events. The mixed-flavour input is the original unweighted sample. [Reproduce the native generation from a clean directory](native-generation.md) · [Event weights and integration records](ew_native_release.py) · [Hard-level selection and comparison](direct_truth.py) · [Combined discovery fit](../reach/direct-ew/README.md)

For example, replaying the four-electron integration channel G2006 with seed 420394 gave the same integral of 0.15199 fb with both event-storage settings. The default setting wrote five events. The revised setting wrote 559 weighted events, including the original five momenta. This test isolates the effect of event storage at fixed matrix elements and integration points. Only one copy of this seed enters the calculation.

To check the loose parton-level rate directly, run from the repository root on Timur. The selection uses the four hard leptons before showering. It requires $116\leq m_{4\ell}<134$ GeV, $p_{T,\ell}>6$ GeV and $|\eta_\ell|<3$. At least one opposite-sign same-flavour pairing must give a smaller pair mass above 6 GeV and a larger pair mass between 60 and 110 GeV.

```sh
rare=discovery/historical/fourlepton_controls
direct=/home/shared/HiggsSSC/student-results/ssc40-historical-20261130/fourlepton/independent-direct-20261208
python3 "$rare/direct_truth.py" --campaign "$direct" --reference "$rare/ew-truth-check.json" \
  "$direct/ew4ljj_mixed/hard/events.lhe.gz" --output /tmp/ssc-direct-ew-truth.json
```

| Hard flavour | Direct events generated | Passing the loose selection | Direct cross section (fb) | Importance-sampled cross section (fb) |
|---|---:|---:|---:|---:|
| Four electrons | 313,257 | 1,226 | 0.00535 ± 0.00084 | 0.01017 ± 0.00225 |
| Two electrons and two muons | 2,500 | 18 | 0.01649 ± 0.00387 | 0.01801 ± 0.00367 |
| Four muons | 323,358 | 1,189 | 0.00528 ± 0.00088 | 0.01387 ± 0.00511 |
| Sum | 639,115 | 2,433 | 0.02712 ± 0.00406 | 0.04205 ± 0.00669 |

The uncertainties in the table describe finite hard-event statistics. The direct four-electron and four-muon rates agree within 0.06 of their combined Monte Carlo standard error, as expected for a flavour-independent hard selection. The three-flavour direct rate is 35.5% below the importance estimate, a difference of 1.9 combined source standard errors. Restoring the earlier native integration-channel normalizations on the same new event shapes gives 0.00707 fb in four electrons and 0.00724 fb in four muons, or 0.03080 fb including mixed flavour. The hard comparison precedes the detector selection. [Full truth-level results and effective event counts](direct-20261208/truth.json) · [Detector projections and event identities](direct-20261208/README.md)

Two integration channels dominate the nominal inclusive error. MadEvent inflates the last-three-iteration error when the iterations disagree. The four-electron channel G1985 originally gave $0.00484\pm1.09$ fb. Four independently seeded repeats with ten times the starting integration budget gave a mean of 0.00166 fb and a between-seed standard error of 0.00056 fb. The corresponding four-muon channel G1001.007 went from $0.000238\pm0.403$ fb to $0.00000885\pm0.00000144$ fb. None of the 330 repeat events passed the loose selection in the table. The study reports the original integrator errors, the repeats and a discovery test allowing the total rate of each affected channel to contribute at the Higgs mass. [Individual integrations and empirical variations](direct-20261208/error-probe.json) · [Discovery sensitivities](../reach/direct-ew/README.md)

### Regenerating the importance samples

A fresh importance-sampled production uses the generation, matrix-library and detector steps below. The packed candidate replay needs only NumPy, SciPy and the small files in this checkout.

```sh
python3 ew_importance.py /path/to/bin/mg5_aMC /work/ew --flavour mixed --cores 4
python3 ew_importance.py /path/to/bin/mg5_aMC /work/ew --flavour 4e --cores 4
python3 ew_windows.py /path/to/bin/mg5_aMC /work/ew /work/windows --interval 115 135 --events 6000 --cores 4
python3 ew_windows.py /path/to/bin/mg5_aMC /work/ew /work/windows --interval 115 135 --events 6000 --cores 4 --seed-offset 151
```

Use the intervals and event counts in the input manifest for the other proposals. Write a JSON map from each proposal flavour to its two `SubProcesses` directories, in the order `rw-proposal`, `rw-colour`. `ew_prepare_windows.py` evaluates both matrix elements, checks the truth mass window and writes the target LHE and immutable per-source weights. The `--colour` evaluation of `ew_matrix.py` returns both of the leading-colour probabilities and the actual contraction of the external jet indices. `ew_reconstruct.py` showers these target events and releases checked mass, subleading dilepton mass and softest-lepton transverse momentum records. `importance_packet.py` packages and projects the result. [Generator and native exports](ew_importance.py) · [Disjoint hard samples](ew_windows.py) · [Matrix evaluation](ew_matrix.py) · [Target colour amplitudes](ew_colour.py) · [Hard-to-detector matching](ew_reconstruct.py) · [Weighted event replay](importance_packet.py)

The [gauge comparison on the 7,900 selected hard events](gauge-comparison.md) evaluates the continuum amplitudes independently in Feynman and unitary gauge with the same shower response. The accepted rate changes by −0.0146% in 120–130 GeV. [Numerical results and input hashes](ew-gauge-check.json)
