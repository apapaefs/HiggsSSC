# Fixed-cone diphoton calculation at 40 TeV

DIPHOX 1.2 computes the direct, single-fragmentation and double-fragmentation contributions at NLO and includes the leading gluon box in the direct piece. We use its bundled CTEQ6M proton densities, BFG set II photon fragmentation functions, five active flavours and renormalization, initial- and final-state factorization scales of half the pair mass. In a bin from 120 to 130 GeV, two photons must each have 20 < pT < 300 GeV, 0.1 < |η| < 2.5 outside the 1.01–1.16 gap, and |cos θ*| < 0.7 in the Collins–Soper frame. Partonic cone isolation permits at most 5 GeV in R = 0.45. We apply these fiducial cuts to each real, virtual and subtraction contribution. The caps on transverse momentum bound the integration domain. [DIPHOX authors’ original code](https://lapth.cnrs.fr/PHOX_FAMILY/diphox.html) · [Original calculation](https://arxiv.org/abs/hep-ph/9911340)

| 120–130 GeV cross section [pb] | Direct, including box | One fragmentation function | Two fragmentation functions | Sum |
|---|---:|---:|---:|---:|
| 40 TeV, GEM fiducial cuts | 3.164 | 0.3833 | 0.0076 | 3.5545 |

Raising the integration cap to 600 GeV gives 3.580 pb, 0.7% above the 300 GeV result. The sum of the numerical integration errors is 0.0534 pb at each cap. [Extended integration](extended-pt.json)

At the nominal cap, fragmentation accounts for 11.0% in this scheme and fiducial region. Individual pieces change with the factorization prescription. The reported numerical error describes convergence and excludes scale, PDF and fragmentation-function uncertainties. The physical rate contains cancellations between subtraction terms. [Integrated results](cone5.json)

To estimate the effect of a prompt replacement, we use the historical 80,000-event direct-photon isolation pilot. Seventy reconstructed pair candidates enter the 120–130 GeV check. Comparing the calorimeter/identification/trigger acceptance with a fixed 5 GeV cone proxy in the same events gives a ratio of 0.595 ± 0.026. Application to DIPHOX gives 2.116 pb, compared with the nominal shower-based direct plus box rate of 1.811 pb. This transfers a particle-level cone response to a parton-level prediction, and uses the same response for the fragmentation component. The 16.8% difference therefore measures a change in the complete prompt model. The alternative discovery calculation applies that common ratio to the genuine-pair spectrum and leaves fake-photon components separate. [Numerical comparison](comparison.json)

## Reproduce the integrations

GNU Fortran, a C compiler, make, Perl and Python 3.12+ suffice for the stand-alone integrated run. The preparation script checks the SHA-256 of the authors’ original archive. It unpacks into a new directory, applies the fiducial function, and builds BASES and DIPHOX. It disables the unused PAW event writer and uses the original integration code. A request to write a PAW event terminates the run. The two-fragmentation integrand uses a gentler mapping of both transverse momenta with the exact analytic Jacobian. The number of calls for this component is ten times the base request. The generators produce selected integrals, without writing event ntuples.

~~~bash
d=discovery/historical/diphoton/diphox
curl -fLsS https://lapth.cnrs.fr/PHOX_FAMILY/src/diphox_1.2.tar.gz -o /tmp/ssc-diphox-1.2.tar.gz
work=$(mktemp -d)
python3 "$d/build.py" /tmp/ssc-diphox-1.2.tar.gz "$work/build"
python3 "$d/run.py" "$work/build" "$work/ssc.json" --name _ssc5 --calls 400000
python3 "$d/run.py" "$work/build" "$work/extended-pt.json" --name _ssc600 --pt-max 600 --calls 450000
python3 "$d/run.py" "$work/build" "$work/atlas.json" --name _atlas14 --detector ATLAS --window 117.956 122.044 --cone-energy 15 --calls 160000
python3 "$d/compare.py" --output "$work/comparison.json"
~~~

The last command uses the released integration results and detector packets. Comparing the output of a new build with the corresponding archived component integrals tests the full integration. The ATLAS configuration uses its own crack, photon thresholds, isolation cone, beam energy and mass window. [ATLAS design detector check](../../lhc/atlas14/README.md)
