# Independent electroweak four-lepton plus jets detector check

The event samples describe the continuum electroweak process at 40 TeV. We apply the same shower, four-lepton selection and detector response used for the other rare prompt backgrounds in the historical analysis. The three native hard samples replace the electroweak contribution in this alternative fit. The five other rare prompt processes and the three control samples come from the existing four-lepton background packet.

## Detector and analysis weights

The mixed-flavour run uses MadEvent unweighted hard events. The same-flavour runs use the native MadEvent phase-space charts and independently seeded replicas. The event table on Timur gives the signed contribution in pb for each hard event, its chart and its seed. There are 100 negative-weight entries among 313,257 four-electron events and 115 among 323,358 four-muon events. The sum over replicas includes each chart's cross section once. The native LHE file contains the same information in its event weights.

For the same-flavour showers, a transport copy supplies a common event weight to Herwig. The six outgoing particle IDs and four-momenta identify the original hard event in the HwSim output. We check all six momenta. If Herwig revisits a hard event we use the first shower, then send the missing events through Herwig with a new seed. For native streams above 16,000 events, the code splits the events into disjoint contiguous blocks and assigns up to 20 workers per flavour. Once the other flavour finishes showering, any remaining blocks can use up to 40 workers. Each block has a fixed seed, independent of which worker processes it. The GEM executable reads all entries in block order. Each original event is matched back to its own block. At 180,000 events or more per flavour, a ROOT `TChain` references the individual block files. Smaller runs write the same ordered entries to a single `TTree`. Each unique hard event must contribute once. Its physical analysis weight is restored from the native event table before filling a histogram.

The hard ID in `gem.csv` and `observables.csv` counts from zero within each flavour. To get the contribution in fb, multiply the row's `generator_weight` and `response_probability` by `1000 × cross_section_pb / generated`. The actual count and the cross section are in the corresponding `projection.json`. Combine rows from the same source before squaring their weights. The packet contains this source covariance and its sum over each mass window. The per-chart integration normalization error and the observed scatter across independently seeded replicas are separate diagnostics. They use the same Monte Carlo integration as the source weights.

The alternative packet `spectra-pilot-normalization.json` assigns each same-flavour chart its archived pilot cross section and uses the same freshly generated events, showers and GEM selections. The mixed-flavour rate and the other eight background records are common to both packets. For every candidate in 100–170 GeV, `fit-sources.csv.gz` gives the native source ID, its cross-section contribution, chart, replica, detector response and both chart integrals. The file `chart-normalizations.csv` also includes charts with zero selected candidates. Pilot-positive charts without fresh support are enumerated with their total cross section in the projection. Their selected shape remains undetermined.

## Rebuild the compact likelihood input

Run the following from the repository root with NumPy and SciPy available.

```bash
d=discovery/historical/fourlepton_controls
release="$d/direct-20261208"
python3 "$d/assemble_direct.py" \
    "$release/ew4ljj_mixed" "$release/ew4ljj_4e" "$release/ew4ljj_4mu" \
    --base "$d/spectra.json" --output /tmp/ssc-native-four-lepton --verify-against "$release"
```

## Repeat the detector step on Timur

The immutable event archive lives under `/home/shared/HiggsSSC/student-results/ssc40-historical-20261130/fourlepton/independent-direct-20261208/`. Each flavour has the native hard events, the shower cards and ROOT files, the per-attempt source matches, and the selected candidates. The same-flavour directories also contain the chart and source tables. Run the integrity check from the parent `fourlepton` directory.

```bash
sha256sum -c SHA256SUMS-direct-native-20261208-v1
```

The following command repeats a same-flavour projection in a new working directory. It needs the Timur Herwig and ROOT installations, NumPy, SciPy and uproot. The archived analysis executables can be copied to the working directory and made executable there. Use the shower seed from the first attempt in the archived projection. The GEM and selected-observable programs both use that seed plus one.

```bash
module load herwig/stable
archive=/home/shared/HiggsSSC/student-results/ssc40-historical-20261130/fourlepton/independent-direct-20261208
name=ew4ljj_4e
src="$archive/$name"
cp "$archive/tools/gem_cutflow" "$archive/tools/chain/observables_chain" .
chmod u+x gem_cutflow observables_chain
seed=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["source_audit"]["attempts"][0]["seed"])' "$src/detector/projection.json")
python3 "$archive/tools/direct_reconstruct.py" "$src/hard/events.lhe.gz" "./$name" \
    "$archive/tools/HW-template.in" "$archive/tools/shower.py" \
    "$PWD/gem_cutflow" "$PWD/observables_chain" --name "$name" --seed "$seed" \
    --weights "$src/hard/sources.csv.gz"
```

The selected-observable reader uses the global event index to reproduce the detector response and the component-local entry to read the particle-count branch. The `validation/` directory contains a later-shard regression and full comparisons against the original observable executable on physically merged trees. The source and binary for the chain-aware reader are in `tools/chain/`.

If a projection records `ordered_relative_TChain`, its full Data tree spans the `shard-*/shower/events/signal.root` files. Open the index at `shower/events/signal.root` in ROOT with the flavour’s `detector` directory as the current directory. With uproot, iterate the shard paths in the order listed in `shower/chain-inputs.txt`.

Use `name=ew4ljj_4mu` to repeat the other same-flavour run. For the mixed channel, use `name=ew4ljj_mixed` and omit the weights argument. The mixed projection can also reuse the archived native shower through `--root "$src/detector/shower/events/signal.root"`.

The hard-generation plan, integration grids, storage-threshold checks and generation programs for the final streams are documented in the separate `generation/` section of the Timur release. Its checksum index is `generation/SHA256SUMS-native-generation-20261208-v1` relative to the new event archive.

The previous mixed-flavour checksum receipt is `../SHA256SUMS-direct-ew4ljj_mixed-v1` relative to the new event archive. The `earlier-short` directory contains the four original generation logs, event files, banners, projection errors and the audited projections of those short runs. The original files contained 537 and 210 four-electron events and 249 and 49 four-muon events. MadEvent reported a target of 2,500 in each banner.
