"""Fold common scalar diphoton decays into signed, stable-Higgs 40 TeV production events.

Run with python3 hard_acceptance.py /home/shared/HiggsSSC/fourlepton/ssc40-20261118/nominal/events
Requires NumPy/SciPy. Outputs JSON on stdout. No event generation or shower is invoked.
"""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.stats import qmc

MODES = ("gg_h", "vbf_h", "wp_h", "wm_h", "z_h", "gg_z_h", "tt_h")
SLICES = ("4e", "4mu", "2e2mu")


def read_higgs(path):
    events = []
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.strip() != "<event>":
                continue
            count, _, weight, *_ = next(f).split()
            higgs = []
            for _ in range(int(count)):
                fields = next(f).split()
                if fields[:2] == ["25", "1"]:
                    higgs.append(list(map(float, fields[6:11])))
            if len(higgs) != 1:
                raise ValueError(f"Expected one undecayed Higgs in {path}")
            events.append([float(weight)] + higgs[0])
    return np.asarray(events)


def accept(events, u, tail=False):
    # z-axis is the Collins-Soper bisector. First boost in the Higgs pT
    # direction, then boost longitudinally by y_H. Both photons share E*=m_H/2.
    w, px, py, pz, energy, mass = events.T
    pt = np.hypot(px, py)
    mt = np.hypot(mass, pt)
    if not np.allclose(energy, np.hypot(mt, pz), rtol=2e-6):
        raise ValueError("Inconsistent LHE Higgs energy")
    y = np.arcsinh(pz / mt)
    ch = (mt / mass)[:,None]
    sh = (pt / mass)[:,None]
    energy = mass[:,None] / 2
    base = 2*u[:,0] - 1
    ct = np.copysign(.7 + .3*np.abs(base), base) if tail else .7*base
    st = np.sqrt(1 - ct**2)
    phi = 2*np.pi*u[:,1]
    cx = st*np.cos(phi)
    cy = st*np.sin(phi)
    good = np.ones((len(events), len(u)), dtype=bool)
    geom = good.copy()
    for sign in (-1, 1):
        pt_rel = np.hypot(ch*cx*sign + sh, cy)
        eta = np.abs(y[:,None] + np.arcsinh(sign*ct/pt_rel))
        good &= (energy * pt_rel > 20) & (eta < 2.5)
        geom &= (eta > .1) & ((eta <= 1.01) | (eta >= 1.16))
    weight = .3 if tail else .7
    return weight*np.column_stack((good.mean(axis=1), (good & geom).mean(axis=1)))


def measure(events, dirs):
    parts = []
    for i in range(0, len(events), 128):
        central = accept(events[i:i+128], dirs)
        tails = accept(events[i:i+128], dirs, tail=True)
        parts.append(np.column_stack((central, central + tails)))
    vals = np.vstack(parts)
    w = events[:,0]
    avg = w @ vals / w.sum()
    err = np.sqrt(np.sum((w[:,None]*(vals-avg))**2, axis=0))/abs(w.sum())
    ratios = avg[:2] / avg[2:]
    residuals = vals[:,:2] - ratios*vals[:,2:]
    ratio_err = np.sqrt(np.sum((w[:,None]*residuals)**2, axis=0)) / (abs(w.sum())*avg[2:])
    return avg, err, ratios, ratio_err


def run(base):
    # Two independent deterministic scrambled angular quadratures check integration.
    dirs = [qmc.Sobol(2, scramble=True, seed=s).random_base2(8) for s in (251125, 251126)]
    result = {}
    for mode in MODES:
        sets = []
        inputs = []
        for dec in SLICES:
            relative = Path("signal_"+mode+"_"+dec)/("hard-"+dec+".lhe.gz")
            path = base/relative
            e = read_higgs(path)
            inputs.append(dict(relative_path=str(relative), sha256=hashlib.sha256(path.read_bytes()).hexdigest(), count=len(e)))
            sets.append(e)
        events = np.concatenate(sets)
        a, err, conditional, conditional_err = measure(events, np.concatenate(dirs))
        b, _, _, _ = measure(events, dirs[0])
        if np.any(a[2:] < a[:2]) or np.any(np.abs(b-a) > .001):
            raise ValueError("Angular integration check did not converge")
        result[mode] = dict(inputs=inputs, count=len(events), nnegative=int((events[:,0] < 0).sum()), nominal_signed_sum=float(events[:,0].sum()),
            conditional_angular_loose=float(conditional[0]), conditional_angular_cracks=float(conditional[1]),
            conditional_angular_mcse_loose=float(conditional_err[0]), conditional_angular_mcse_cracks=float(conditional_err[1]),
            acceptance_loose=float(a[0]), acceptance_cracks=float(a[1]), mcse_loose=float(err[0]), mcse_cracks=float(err[1]),
            preangular_loose=float(a[2]), preangular_cracks=float(a[3]), preangular_mcse_loose=float(err[2]), preangular_mcse_cracks=float(err[3]),
            preangular_half_rule_shift_loose=float(b[2]-a[2]), preangular_half_rule_shift_cracks=float(b[3]-a[3]),
            half_rule_shift_loose=float(b[0]-a[0]), half_rule_shift_cracks=float(b[1]-a[1]))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("events",type=Path)
    print(json.dumps(run(parser.parse_args().events), indent=2,allow_nan=False))
