# Bottom-fusion signal in inclusive diphotons

At 40 TeV and a Higgs mass of 125 GeV, the reference five-flavour NNLO bottom-fusion rate of 2.77 pb gives 6.2879 fb of Higgs decays to two photons before cuts. We generated 10,000 events in each of three hard-process samples with PYTHIA 8.318. All three use Monash tune settings, internal PDF set 13, the standard shower and underlying event, hadronization and a forced diphoton decay. We apply the same GEM cell isolation, shower and track requirements, angular selection and trigger as for the seven core signal samples. [Production-rate source](../../../gem_signal/README.md) · [PYTHIA Higgs processes](https://pythia.org/latest-manual/HiggsProcesses.html) · [Source-level response](response.cc)

| Sample | Acceptance after trigger | Efficiency relative to PYTHIA ggF |
|---|---:|---:|
| Inclusive bottom fusion | 16.74 ± 0.27% | 1.054 ± 0.024 |
| Gluon fusion | 15.88 ± 0.26% | 1 |
| Bottom–gluon fusion with a hard b recoil | 16.53 ± 0.27% | 1.040 ± 0.024 |

The independently simulated inclusive bottom-fusion efficiency gives **1.053 ± 0.017 fb**. Applying the measured relative efficiency to the 17.86% ggF efficiency from the production calculation gives **1.184 ± 0.037 fb**, about 1.1% of the 106.30 fb seven-mode signal. The equal-efficiency estimate was 1.12 fb. All errors in this comparison describe finite simulation. The absolute difference between the two acceptance estimates also reflects differences between the PYTHIA shower and the higher-order production calculation with Herwig. [Cutflows, mass templates and uncertainties](acceptance.json)

For the inclusive bottom sample we require incoming b and anti-b quarks in PYTHIA subprocess 901. For the separate hard-recoil test we select an incoming bottom or antibottom and a gluon in subprocess 911 and require a hard-scattering transverse momentum greater than 25 GeV. Normalizing its efficiency in the same manner gives 1.168 ± 0.037 fb. The resolved sample tests how the extra bottom quark affects photon selection. Its hard final state overlaps radiation in the inclusive shower and has no separate additive yield in this study. A matched four- and five-flavour prediction would be needed to interpret the bottom-jet distribution as an exclusive cross section. [PYTHIA 8.3 manual](https://arxiv.org/abs/2203.11601)

The student command reads compact per-event packets and recalculates the efficiencies and binned mass templates. To replay this check alone, from the repository root run

~~~bash
python3 discovery/historical/diphoton/bbh/acceptance.py --replay --output /tmp/ssc-bbh.json
~~~

Hard-event regeneration requires a ROOT development installation, a C++17 compiler and the PYTHIA bindings. The following commands use a separate output directory.

~~~bash
python3 -m pip install pythia8mc==8.318.3
bbh=discovery/historical/diphoton/bbh
mkdir -p /tmp/ssc-bbh-replica
c++ -O2 -std=c++17 -shared -fPIC -I. $(root-config --cflags) "$bbh/response.cc" -o /tmp/ssc-bbh-replica/response.so $(root-config --libs)
python3 "$bbh/acceptance.py" --response /tmp/ssc-bbh-replica/response.so --packets /tmp/ssc-bbh-replica/events.npz --output /tmp/ssc-bbh-replica/acceptance.json
~~~

Each process has four independent replicas of 2,500 accepted hard-process events. The packet archive records seven response variables for each generated event, including zero response. The JSON file reports the seed and source counts for each replica. The normalization uses the physical Higgs branching fraction once. [Release packets](events.npz)
