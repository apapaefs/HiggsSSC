# Gauge comparison for the electroweak four-lepton background

We evaluated the tree-level non-Higgs electroweak continuum on each physical hard event with a reconstructed mass in 100–170 GeV. Independent MadGraph exports use unitary and Feynman gauge in the same fixed-width Standard Model. The squared matrix elements sum over the external helicities and colours and include identical-lepton exchange. Their ratio multiplies the archived event weight for the same shower, detector response and source assignment.

| Reconstructed mass | Unitary gauge [fb] | Feynman gauge [fb] | Relative change |
|---|---:|---:|---:|
| 120–130 GeV | 0.001158699173 | 0.001158530550 | −0.01455% |
| 110–160 GeV | 0.03134183580 | 0.03134238511 | +0.001753% |
| 100–170 GeV | 0.03299949128 | 0.03299995505 | +0.001405% |

There are 7,900 distinct hard sources and 7,902 accepted mass assignments. Some individual squared matrix elements change with gauge choice. The largest relative difference among the displayed sources is 15.07%. The median absolute change among these sources is 0.0396%, and 95% change by less than 0.878%. In every populated flavour and 0.5 GeV mass bin, the shift is below 0.021 of the source Monte Carlo standard error. The source that contributes 59.3% of the scan integral at 156.9999 GeV changes by +0.002282%. Integrated changes are small compared with the 0.000160 and 0.01906 fb Monte Carlo standard errors in the peak and scan. They give no explanation for the discrepancy with the separate direct-integration pilot. The test keeps the shower colour assignments fixed and covers the events available in the simulation. It does not measure bias from incomplete sampling or the omission of the Higgs diagrams.

The numeric record includes the checksums of the compact detector packet, archived spectra, matrix evaluator and every original LHE proposal and parameter card. From a repository checkout, use the immutable original hard files from the student area on Timur, MadGraph5_aMC 3.5.15, Fortran, make and NumPy. The matrix evaluator reads the native MadGraph dynamic libraries.

```sh
controls="$PWD/discovery/historical/fourlepton_controls"
proposals=/home/shared/HiggsSSC/student-results/ssc40-historical-20261130/fourlepton/weighted-ew/proposals
python3 "$controls/ew_gauge_check.py" \
  --mg5 /path/to/MG5_aMC_v3_5_15/bin/mg5_aMC \
  --proposals "$proposals" --controls "$controls" \
  --work /path/to/scratch/ssc-ew-gauge --output /tmp/ew-gauge-check.json
```

The first call builds four native amplitude libraries. Later calls in the same work directory reuse them. Input sources and numerical rates can be compared directly to the released JSON. The build and run times depend on the system.

With prebuilt Feynman-gauge libraries, a fresh export and compilation of both unitary-gauge kernels took 94 s on the local system. Reading the frozen inputs and reevaluating both hard amplitudes on the accepted sources added 21 s. The independent comparison using the original unitary production matrices agreed to numerical precision.
