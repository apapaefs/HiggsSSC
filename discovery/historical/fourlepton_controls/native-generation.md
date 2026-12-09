# Regenerating the independent same-flavour electroweak continuum

The two samples contain the non-Higgs electroweak matrix element for four same-flavour charged leptons and two light partons at a proton–proton energy of 40 TeV. MadEvent integrates 876 phase-space charts for each flavour. Each chart partitions the flavour-summed matrix element according to its phase-space map.

On Timur the student archive is `/home/shared/HiggsSSC/student-results/ssc40-historical-20261130/fourlepton/independent-direct-20261208/`. Its `generation` directory contains the native MadGraph 3.5.15 exports, executable, libraries, cards, pilot integrals, available pilot grids, signed chart records and original seed plan. To reproduce the samples in a new working directory, use Python 3.11, GNU Make and gfortran on Timur. Set `tools` to the absolute path of this directory in the checkout and `archive` to the archive's `generation` directory.

```bash
(cd "$archive" && sha256sum -c SHA256SUMS-native-generation-20261208-v1)
mkdir -p exports
for flavour in 4e 4mu; do
    tar -xzf "$archive/native-export-and-grids-${flavour}.tar.gz" -C exports
done
python3.11 "$tools/ew_native_campaign.py" exports campaign --cores 75 \
    --seed 420019 --target 7300 --min-points 320 --dominant-points 4000 --storage-tail 0.30
python3.11 "$tools/ew_native_release.py" campaign release
```

`--target` sets the allocation of integration work. The actual event count comes from the signed LHE records. Each chart, including every pilot-zero chart, receives its own seed and integration budget. High-rate charts receive independent replicas. The rate assigned to a replica's event is its signed native weight divided by the sum of signed native weights, multiplied by the replica's signed integral and divided by the number of replicas in that chart. Summing those contributions across all events gives the full cross section in pb. In each flavour release, `sources.csv.gz` supplies the physical contribution `weight_pb` and the original chart, replica, RNG seed and zero-based native event index. The average of `XWGTUP` in `events.lhe.gz` is the same cross section. `charts.csv` gives the integral and integration error for every replica. `chart-totals.csv` combines the replicas of each chart and gives its inclusive and 120–130 GeV precision. `summary.json` reports the effective counts, defined as (∑w)² / ∑w², for the inclusive sample and the listed hard-mass intervals. The detector projection can have smaller effective counts.

MadEvent's `trunc_max` sets the final rejection threshold applied when writing the event file. Events above the reference weight keep their signed physical weight. The implementation changes the threshold from 0.01 to 0.30 in a private copy of `run_config.inc`, recompiles `unwgt.o` and relinks with the original matrix-element objects. The original run began with 0.01. Its 126 pre-switch packets were replayed with the same random seeds to provide one storage setting throughout. The release uses each seed once. The archived `storage-pairs.csv` files record the per-packet numerical checks. For example, 4μ chart G2012 at seed 536165 gave 8.1080 × 10⁻⁵ ± 8.0275 × 10⁻⁶ pb in both runs. Increasing the storage fraction yielded 152 distinct records in place of 14, and the effective count increased from 14.0 to 76.2. The new file contains all 14 original hard momenta. A fresh run at 0.30 generates the full weighted record directly.

`unweighted-indices.csv.gz` provides a separate comparison obtained by drawing once per source event with probability |w| / max |w|. Each accepted source has signed contribution ±max |w|. The discovery analysis uses the entire weighted sample. Use `weight_pb` to compute detector yields, including the MC variance from the source weights. Quantify the upper uncertainty in a low-statistics mass bin even when its simulated count is zero.

### Checking two anomalous integration errors

For 4e chart G1985 and 4μ chart G1001.007 the last three integration iterations gave widely separated estimates. MadEvent scales the estimated error by the square root of the reduced χ² when it exceeds one (`Source/dsample.f`). Each nominal chart produced three events. Their truth masses ranged from 248 to 394 GeV in 4e and 363 to 949 GeV in 4μ. These six events have little power to constrain a tail near 125 GeV. The nominal sample includes the charts and their original uncertainties.

A separate calculation uses four new seeds per affected chart, 3,200 starting points in each integration and the same original grid, integrand and event-storage setting. The comparison uses the unweighted mean of the four *integral estimates*, propagating their individual integration errors and measuring their between-seed scatter separately. The eight supplemental runs are independent of the nominal discovery sample. Run the following after regenerating the nominal samples.

```bash
python3.11 "$tools/ew_native_error_probe.py" exports campaign \
    --reference "$archive/error-probe/baseline.json" --workers 4
```

The student archive provides the individual seeds, native iteration results, comparison with the two original pilot integrations for both flavours, and the source records used for the loose 116–134 GeV check under `generation/error-probe`.
