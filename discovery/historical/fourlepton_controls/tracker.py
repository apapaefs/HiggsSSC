"""Evaluate the documented GEM tracker hypotheses on mass-selected four-lepton probes."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
FLAVOURS = ('4e', '4mu', '2e2mu')
SOURCE = 'https://lss.fnal.gov/archive/other/ssc/ssc-gem-tn-93-408.pdf#page=36'


def project(archive, windows, probabilities, shared_fraction):
    with np.load(archive, allow_pickle=False) as data:
        events = data['events']
        processes = data['processes'].tolist()
    selected = np.zeros(len(events), dtype=bool)
    for i, flavour in enumerate(FLAVOURS):
        lo, hi = windows[flavour]
        selected |= ((events['flavour'] == i) & (events['mass_gev'] >= lo)
                     & (events['mass_gev'] < hi))
    rows = events[selected]
    factors = np.zeros(len(rows))
    for kind in np.unique(rows['region']):
        probs = [probabilities[k] for k in kind.split('+')]
        # Mix independent decisions with decisions made from one shared uniform variate.
        factors[rows['region'] == kind] = (1-shared_fraction)*np.prod(probs) + shared_fraction*min(probs)
    results = []
    for i, sample in enumerate(processes):
        for visible in (.5, 1.):
            mask = (rows['sample'] == i) & (rows['visible_fraction'] == visible) & (factors > 0)
            subset = rows[mask]
            weights = subset['coefficient_fb'] * factors[mask]
            _, src = np.unique(subset['source'], return_inverse=True)
            grouped = np.bincount(src, weights=weights)
            rates = {kind: float(weights[subset['region'] == kind].sum())
                     for kind in np.unique(subset['region'])}
            results.append(dict(sample=sample, visible_fraction=visible, sources=len(grouped),
                                rate_fb=float(grouped.sum()), mc_se_fb=float(np.linalg.norm(grouped)),
                                rates_by_probe_fb=rates))
    upper = sum(max(r['rate_fb'] + r['mc_se_fb'] for r in results if r['sample'] == sample)
                for sample in processes)
    return dict(shared_fraction=shared_fraction,
                per_source=results, sum_of_larger_rate_plus_mc_se_fb=upper)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--windows', type=Path, required=True,
                        help='Instrumental sweep for the study, containing flavour-specific 125 GeV windows')
    parser.add_argument('--candidates', type=Path, default=HERE/'fake-candidates.npz')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    study = json.loads(args.windows.read_text())
    windows = study['windows_gev']
    configs = [('original_jet_only', 1/123750., 0., 0.), ('tracker_jet_only', 1e-5, 0., 0.),
               ('tracker_partner_veto', 1e-5, .001, 0.), ('tracker_without_partner_veto', 1e-5, .01, 0.),
               ('tracker_and_sdc_muons', 1e-5, .001, 5e-5),
               ('tracker_without_veto_and_sdc_muons', 1e-5, .01, 5e-5)]
    results = {}
    for name, jet, photon, muon in configs:
        probabilities = dict(je=jet, ge=photon, jmu=muon)
        results[name] = dict(probabilities=probabilities,
                             models=[project(args.candidates, windows, probabilities, correlation)
                                     for correlation in (0., 1.)])
        def difference(fraction):
            projected = project(args.candidates, windows, probabilities, fraction)
            return projected['sum_of_larger_rate_plus_mc_se_fb'] - study['signal_fb']
        if difference(0) < 0 < difference(1):
            results[name]['shared_fraction_reaching_signal_cap'] = brentq(difference, 0., 1.)
    output = dict(windows_gev=windows, data_source=SOURCE, results=results, lepton_signal_fb=study['signal_fb'],
                  muon_source='https://doi.org/10.2172/7121463',
                  probability_scope='40 TeV jet and photon to single-electron transfer hypotheses. '
                  'The tracker working points come from a 150 GeV Higgs and dijet GEANT study. '
                  'The additional factor of ten for the partner veto was a projection. '
                  'Applying the same factors to soft probes and either charge is an extrapolation. '
                  'The SDC comparison uses its UA1 ratio of inclusive muon background to jets at equal pT '
                  'without isolation. Treating this spectrum ratio as a GEM per-jet probability is a sensitivity test. '
                  'Two electrons from the same photon are outside these samples.',
                  rate_scope='Union over eligible assignments and processes. The two visible fractions are alternatives. '
                  'The calculation groups the variance by independent shower. The sum over samples of the larger '
                  'rate plus one source standard error is a sensitivity assumption, without a coverage guarantee.')
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False) + '\n')


if __name__ == '__main__':
    main()
