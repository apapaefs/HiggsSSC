# Additional four-lepton backgrounds at 40 TeV

We generated independent positive-weight Born samples with MadGraph5_aMC 3.5.15 and `nn23lo1` at 40 TeV, then ran each through the four-lepton Herwig/HwSim chain. The mass and lepton flavour for every accepted detector outcome come from the same GEM selection used for the signal. Each hard rate includes its specified decays. Each sample has 2,500 hard events. The [process definitions, seeds and generator cuts](generate.py) and [binned rates, covariances, source hashes and control coefficients](spectra.json) accompany the calculation.

| Sample | Hard final state and scope |
|---|---|
| Top pair plus Z | Both top quarks decay to bW. The two W bosons decay to eν or μν and the Z to ee or μμ. |
| WWZ, WZZ, ZZZ | Direct charged e/μ decays of the W and Z bosons. A second ZZZ sample includes two charged-lepton pairs and one invisible Z decaying to any of the three neutrino flavours. |
| Electroweak four leptons plus two jets | Separate 4e, mixed and 4μ matrix elements at QCD order zero. All diagrams through photons or Z bosons, including identical-lepton exchange, enter at this order after removing Higgs diagrams. Jets contain u, d, s, c, antiquarks or gluons. The generator requires two resolved jets with transverse momenta above 10 GeV, pseudorapidity within 5 and separation above 0.4. |
| WZ plus one jet | Three generator-level charged leptons. The shower can produce an additional lepton. Jet and photon probes test instrumental backgrounds. |
| Neutral-current dileptons plus two light/charm jets | Two charged leptons and two resolved jets at QCD order two. Events with charm partons and particles produced in the shower can give additional real leptons. The same events provide light-jet and charm-jet misidentification opportunities. |
| Neutral-current dileptons plus one photon | Two charged leptons with an explicit real photon. We count photons that could supply one conversion electron together with another lepton or another probe. |

The extra prompt spectra include the first three rows only. In a triboson event where a boson decays into two light jets in association with two lepton pairs, the electroweak four-lepton plus two-jet matrix element already includes the corresponding hadronic resonance. The other triboson samples use fully leptonic final states. The quark-initiated neutral-current continuum in the main study is calculated through NLO QCD. The two-jet pure-electroweak term here is an additional coupling order. Mixed QCD–electroweak interference, initial-state bottom and photon contributions, tau feed-down, single top and rare processes outside the specified decay modes require additional calculations. The shower produces leptons from heavy hadrons. Inclusive WZ, dilepton+jets and dilepton+photon controls can overlap in radiation or heavy flavour with other controls. Each is reported separately.

## Rates, Monte Carlo errors and upper limits

The 420 cells index each 0.5 GeV bin from 100 to 170 GeV in 4e, 4μ and mixed flavour, in that order. Multiplying the sum of detector response probabilities by the hard cross section divided by the number of generated sources gives the rate in fb. We add the two-bin products from each source before summing over events, including between flavours. The stored covariance uses the uncentred sum of these products, appropriate for the Poisson MC convention. The same computation for 110–160 and 120–130 GeV gives the Monte Carlo standard error on each integrated yield.

For each window we also count hard events with any potential selected outcome. Each such event contributes a total response probability at most one. A one-sided binomial Clopper–Pearson bound on the probability of a candidate therefore bounds the mean accepted fraction. We use a Bonferroni allocation among the independent prompt classes and add their upper rates. This bound covers finite hard-event and detector-smearing statistics at the generated hard cross sections. The quoted confidence level applies to each mass window separately. Hard perturbative uncertainties, model assumptions and sources outside these samples require separate treatment. See [historical four-lepton selection and separate bottom/top controls](../fourlepton/README.md).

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

We evaluate the complete non-Higgs electroweak $pp\to 4\ell jj$ tree-level matrix element at 40 TeV on independently generated hard phase-space points. The auxiliary process is electroweak $pp\to Hjj$, with a freely chosen scalar pole, width and decay to the selected hard leptons. Its role is numerical importance sampling. Its cross section and angular distribution are replaced point by point by the ratio of spin- and colour-summed matrix elements. Each point in proposal $a$ contributes $w_i=1000\,\sigma_a |\mathcal{M}_{\rm EW}(x_i)|^2/(N_a|\mathcal{M}_a(x_i)|^2)$ fb for a positive unweighted proposal measured in pb. We read the actual event-level LHE normalisation and number of emitted events. The absolute target weight includes all colour interference and the exchange of identical leptons. The calculation uses the recorded event's factorisation scale, 20 TeV proton beams and the built-in NNPDF2.3 LO PDF. A proposal has the same 60 incoming-quark/unordered-jet flavour classes as the direct calculation after interchanging the identical proton beams. [Matrix-element reweighting method](https://doi.org/10.1140/epjc/s10052-016-4533-7) · [Full flavour-coverage check](ew_flavour_support.py)

The central proposals cover adjacent truth intervals of 90–115, 115–135, 135–160 and 160–185 GeV. Within each interval the scalar pole is the midpoint and its width is one twentieth of the interval. The MadGraph decay-window setting is ten widths. We check the four-lepton invariant mass from every emitted event. The peak region also has an independently seeded proposal. Independent estimates in the same physical interval are averaged with weights proportional to their emitted event counts. Different intervals are added. The generator requires lepton $p_T>5$ GeV, $|\eta|<3$, the documented 4 GeV dilepton cutoff, jet $p_T>10$ GeV, $|\eta_j|<5$ and $\Delta R_{jj}>0.4$. The exclusive triboson final states and hard-quark flavours are those defined above. The high- and low-mass supplementary samples test migration from outside the nominal boundaries.

Before showering we remove the auxiliary scalar and its decay record, pass only the incoming and six outgoing non-Higgs particles, and assign the jet colour connections using the target amplitudes. For each allowed colour flow $a$ the leading-colour shower probability is proportional to $C_{aa}\sum_h|J_a(h)|^2$, where $C$ is the MadGraph colour metric and $J_a$ is its helicity amplitude in that flow. The matrix element used for the hard weight still sums over all $C_{ab}J_aJ_b^*$. The untouched and colour-instrumented kernels give identical squared amplitudes on every checked point of the first mixed- and same-flavour Higgs-region proposals. Herwig showers the continuum external state with those target colour connections. The same-flavour hard calculation uses massless electrons and muons. The two detector samples receive disjoint even and odd event identifiers, respectively, with inverse sampling-fraction normalisation. Their hard proposal integration uncertainty is common.

A small positive audit marker occupies the nominal LHE weight during the sequential Herwig run. The physical weight accompanies the event in a separate source packet. We match every showered event to its unique original marker and check the six outgoing PDG codes and four-vectors against the hard event before evaluating the GEM selections. Multiple possible identified-lepton assignments from one source contribute their sum to each bin and a correlated outer product to its covariance. Uncertainty on each common hard proposal integral is supplied separately as a one-standard-error change in every populated mass bin. For weighted Monte Carlo the effective event count is $(\sum w)^2/\sum w^2$. Sparse or empty tails require a separate assessment of the unsampled rate. The binomial count bounds used for the five unweighted rare samples do not apply to a general importance-weighted phase-space integral.

A fresh production uses the generation, matrix-library and detector steps below. The packed candidate replay needs only NumPy, SciPy and the small files in this checkout.

```sh
python3 ew_importance.py /path/to/bin/mg5_aMC /work/ew --flavour mixed --cores 4
python3 ew_importance.py /path/to/bin/mg5_aMC /work/ew --flavour 4e --cores 4
python3 ew_windows.py /path/to/bin/mg5_aMC /work/ew /work/windows --interval 115 135 --events 6000 --cores 4
python3 ew_windows.py /path/to/bin/mg5_aMC /work/ew /work/windows --interval 115 135 --events 6000 --cores 4 --seed-offset 151
```

Use the intervals and event counts in the input manifest for the other proposals. Write a JSON map from each proposal flavour to its two `SubProcesses` directories, in the order `rw-proposal`, `rw-colour`. `ew_prepare_windows.py` evaluates both matrix elements, checks the truth mass window and writes the target LHE and immutable per-source weights. The `--colour` evaluation of `ew_matrix.py` returns both of the leading-colour probabilities and the actual contraction of the external jet indices. `ew_reconstruct.py` showers these target events and releases checked mass, subleading dilepton mass and softest-lepton transverse momentum records. `importance_packet.py` packages and projects the result. [Generator and native exports](ew_importance.py) · [Disjoint hard samples](ew_windows.py) · [Matrix evaluation](ew_matrix.py) · [Target colour amplitudes](ew_colour.py) · [Hard-to-detector matching](ew_reconstruct.py) · [Weighted event replay](importance_packet.py)
