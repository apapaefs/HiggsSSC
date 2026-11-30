# Isolated prompt diphotons at 13 TeV

ATLAS unfolded its 139 fb⁻¹ sample to two leading prompt photons with transverse momenta above 40 and 30 GeV, $|\eta|<2.37$ outside $1.37<|\eta|<1.52$, and $\Delta R_{\gamma\gamma}>0.4$. At particle level the underlying-event-corrected isolation transverse energy in a radius-0.2 cone must be below 9% of each photon's transverse momentum. The unfolded measurement includes Higgs decays, estimated by ATLAS to contribute a few percent in the relevant mass bin. [ATLAS §§4–5, 8–9](https://arxiv.org/pdf/2107.09330) · [ATLAS HEPData mass table](https://doi.org/10.17182/hepdata.104925.v1/t4)

In the bin containing 125 GeV (118.5–126.0 GeV), the measured cross section is **0.23047** pb/GeV. The following residuals compare published predictions under the same fiducial cuts. The uncertainties are absolute binwise variations in pb/GeV, obtained by summing the independent up/down source envelopes in quadrature.

| Source | Cross section [pb/GeV] | Down/up [pb/GeV] | Theory/data − 1 |
|---|---:|---:|---:|
| ATLAS data | 0.23047 | 0.01620 / 0.01659 | — |
| DIPHOX NLO, cone isolation and fragmentation functions | 0.16295 | 0.02262 / 0.02370 | −29.30% |
| NNLOJET NNLO, hybrid isolation | 0.21742 | 0.01252 / 0.01424 | −5.66% |
| Sherpa MEPS@NLO | 0.23908 | 0.03887 / 0.05230 | +3.74% |

The DIPHOX central predictions also lie 26.8% below data at 112–118.5 GeV and 30.0% below at 126–133.5 GeV. Over the full fiducial phase space ATLAS measured $31.4\pm0.1\,\mathrm{(stat.)}\pm2.4\,\mathrm{(syst.)}$ pb. DIPHOX predicts $20.8^{+3.2}_{-2.9}$ pb, NNLOJET NNLO $29.7^{+2.4}_{-2.0}$ pb and Sherpa $33.2^{+7.7}_{-5.6}$ pb. The full mass spectrum includes 71 bins. [Table 5 and Figure 11](https://arxiv.org/pdf/2107.09330#page=26) · [Bin values and theory/data ratios](spectrum.csv) · [Mass-spectrum comparison (PDF)](fragmentation.pdf)

DIPHOX includes direct production, the leading gluon box and single- and double-fragmentation terms at its stated order. In an SSC variation using such a prediction, replace the entire genuine prompt continuum, including the existing box. Continue to count jets reconstructed as photons from hadron decays in the reducible background. The LHC difference includes changes in perturbative order, phase space and isolation as well as photon fragmentation. Transferring the magnitude of any one residual to 40 TeV requires a calculation with SSC cuts. The historical GEM NLL ratio was evaluated at 40 TeV and serves a different comparison.

Run `python3 discovery/historical/gem/atlas13/compare.py` from the project root. It verifies the checksum of the archived CC0 ATLAS `yy_m` table and recalculates the ratios and uncertainties without network access. The lower panel shows the data uncertainty. The CSV includes individual theory uncertainties summed bin by bin. Fits combining several bins should use the published correlated sources and bootstrap replicas. [Original machine-readable table](https://www.hepdata.net/download/table/ins1887997/yy_m/json)
