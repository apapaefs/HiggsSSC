"""Reconstruct the 120 GeV counting benchmark in the 14 TeV CMS Physics TDR."""
import argparse
import json
import math
from pathlib import Path

from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
SOURCE = 'https://cds.cern.ch/record/942733/files/lhcc-2006-021.pdf#page=46'


def significance(exposure, signal_fb, background_fb, profiled):
    s, b = exposure*signal_fb, exposure*background_fb
    n = b + s
    mean = b
    penalty = 0.
    if profiled:
        # Table 2.7's counting experiment uses a fitted continuum. Model the
        # quoted shape and finite sideband errors with one Gaussian observation.
        variance = b*b*(.005**2 + .004**2*20/exposure)
        # Positive solution to mean**2 + (variance-b)*mean - variance*n = 0.
        delta = b-variance
        root = math.hypot(delta, 2*math.sqrt(variance*n))
        mean = (delta+root)/2 if delta >= 0 else 2*variance*n/(root-delta)
        penalty = (mean-b)**2/variance
    return math.sqrt(max(0., 2*(n*math.log1p((n-mean)/mean)-(n-mean)) + penalty))


def calculation():
    rates = {'born':44, 'box':31, 'gamma_jet_two_prompt':40,
             'gamma_jet_prompt_fake':34, 'jets':27, 'dielectrons':2}
    rows = []
    for width, efficiency in [(1., .18), (1.5, .22), (2.5, .26), (5., .29)]:
        s = 97.5*efficiency
        b = 2*width*sum(rates.values())
        # The fixed fractional shape error sets the asymptotic significance.
        high = None
        if s/(.005*b)>5:
            high = brentq(lambda L: significance(L,s,b,True)-5, .01, 1e5)
        rows.append(dict(half_window_gev=width, signal_efficiency=efficiency,
                         signal_events_20_fb_inv=20*s, background_events_20_fb_inv=20*b,
                         local_5sigma_known_fb_inv=25/significance(1.,s,b,False)**2,
                         local_5sigma_profiled_fb_inv=high))
    return dict(energy_tev=14, mass_gev=120, source=SOURCE, tdr_tables=[2.1,2.4,2.5,2.7],
                inclusive_sigma_times_br_fb=97.5, background_fb_per_gev=rates, windows=rows,
                best_tabulated_known_fb_inv=min(r['local_5sigma_known_fb_inv'] for r in rows),
                best_tabulated_profiled_fb_inv=min(r['local_5sigma_profiled_fb_inv'] for r in rows if r['local_5sigma_profiled_fb_inv'] is not None),
                published_counting_fb_inv={'known':27.4,'with_systematics':48.7},
                published_twelve_categories_fb_inv={'known':19.3,'with_systematics':22.8},
                published_optimized_eventwise_fb_inv=7.7,
                assumptions='Published 40 and 35 GeV photon pT thresholds, track and ECAL/HCAL isolation. '
                'CMS tabulated its selection and window efficiency relative to all generated signal. '
                'Continuum is uniform within each window. We minimize over the four published widths. '
                'Median sensitivity uses the fixed-mass Asimov profile likelihood. The Gaussian constraint includes '
                'a fixed 0.5 percent fit-shape error and a 0.4 percent statistical error at 20 fb^-1, scaled with luminosity. '
                'CMS optimized the counting window and evaluated its confidence levels with pseudoexperiments.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=HERE/'cms-design.json')
    args = parser.parse_args()
    args.output.write_text(json.dumps(calculation(), indent=2, allow_nan=False)+'\n')
