# ATLAS design selections at 14 TeV

The original ATLAS report specifies the 120 GeV diphoton counting experiment, 130 and 140 GeV checks, and the low-mass four-lepton cutflows. We use the no-pileup rows for these comparisons. [ATLAS expected-performance study, Higgs chapters](https://arxiv.org/abs/0901.0512)

**Diphoton signal.** We generated 180,000 PYTHIA 8.318 events for ggF, VBF, VH and ttH over three masses. Showered hard-process kinematics determine the acceptance of leading and subleading photon pT above 40 and 25 GeV and |η| < 2.37, excluding 1.37–1.52. We fit the remaining joint photon-identification efficiency at 120 GeV using the published 0.936 trigger efficiency and Table 5 total selection efficiency. We infer the production mixture from the four accepted entries of Table 8 at the same mass. At the independent masses of 130 and 140 GeV the efficiencies are 37.34 ± 0.33% and 38.54 ± 0.45%, compared with 38% and 39%. The mass-window transfer gives 26.96% and 27.83%, compared with 28% and 29%. Keeping the 120 GeV fractional resolution fixed gives widths of 1.58 and 1.70 GeV against 1.54 and 1.66. The errors come from independent MC replicas and exclude errors in the detector transfer. [Per-mode counts and reproduction](acceptance.json)

**Diphoton continuum.** A separate fixed-cone DIPHOX integration gives 0.8174 pb at 14 TeV in the 4.088 GeV-wide window centred on 120 GeV. We impose ATLAS's 40 and 25 GeV thresholds, fiducial cuts and 15 GeV isolation in R = 0.4. The direct (including box), single- and double-fragmentation terms contribute 0.5592, 0.2403 and 0.01795 pb. Transferring the conditional photon efficiencies from the independent signal test gives 553.3 fb versus 562 fb in ATLAS Table 8. Combined with the 318, 49 and 18 fb reducible backgrounds quoted by ATLAS, this predicts a total of 938.3 fb versus its published 947 fb. The signal-to-continuum detector transfer and the use of tabulated reducible backgrounds limit this check. [Integration and errors](continuum.json) · [40 TeV transfer and generator recipe](../../diphoton/diphox/README.md)

**Four leptons.** We generated 10,000 independent tree-level \(gg\to H\to4e,4\mu,2e2\mu\) events at each of 120, 130 and 140 GeV. The four-body matrix elements include the interference between pairings of identical leptons. The generator filter is pT > 5 GeV and |η| < 2.7 for each lepton. Four leptons then need pT > 7 GeV and |η| < 2.5, at least two above 20 GeV and two opposite-sign same-flavour pairs. We choose the pair closest to the Z mass within 15 GeV. The other pair needs mass above 15, 20 and 30 GeV at the three hypotheses. The filter efficiencies are 52.48%, 57.73% and 61.19%, compared with 58.4%, 63.3% and 66.2% in Table 1 for the ggF and VBF mixture. Using ATLAS's pre-filter cross sections, we calibrate the remaining identification, isolation, impact parameter and mass-window response at 130 GeV separately by flavour. The 120/140 GeV tests give 0.251/1.364 fb against 0.281/1.511 fb. Residuals include the ggF-only Born recoil and the mass-dependence of lepton response. The earlier 14 TeV background significance reconstruction still uses ATLAS's published reducible yields. [All cut stages and flavour ratios](fourlepton.json)

~~~bash
d=discovery/historical/lhc/atlas14
python3 "$d/acceptance.py" --replay "$d/acceptance.json" --output /tmp/atlas14-photons.json
python3 "$d/fourlepton.py" --replay "$d/fourlepton.json" --output /tmp/atlas14-leptons.json
~~~

For fresh photon generation use the PYTHIA 8.318.3 Python package and run the acceptance program without the replay option. For fresh lepton generation use a disposable MG5 3.5.15 installation with the project's effective gluon–Higgs model and the same 14 TeV beam energy.

~~~bash
work=$(mktemp -d)
python3 discovery/historical/fourlepton/generate.py "$PWD/MG5_aMC_v3_5_15/bin/mg5_aMC" "$work/run" --mode ggf --ecm-gev 14000 --masses 120 130 140 --cores 5 --events 10000
python3 "$d/fourlepton.py" --events "$work/run/ggH4l/Events" --output "$work/fourlepton.json"
~~~
