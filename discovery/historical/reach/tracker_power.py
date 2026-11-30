"""Calculate sufficient discovery exposures for the GEM central tracker control projections."""
import argparse
import json
from pathlib import Path

from auxiliary_power import effective_exposure
from inputs import HIST
from scan import ALPHA
from sideband_power import OnOff
from simultaneous import optimized


def calculate(joint_path, tracker_path):
    joint = json.loads(joint_path.read_text())
    tracker = json.loads(tracker_path.read_text())
    scenario = joint['scenario']
    model = OnOff('combined', scenario)
    photon = OnOff('diphoton', scenario)
    photon.p0 = joint['photon_null_transfer']['fraction_ceiling']
    masses = len(model.model.mass)
    exposures = effective_exposure(HIST/'fourlepton/hf.json')
    if abs(tracker['lepton_signal_fb'] - model.s4) > 1e-8:
        raise ValueError('Tracker probabilities and discovery calculation use different signal windows')
    photon_power = {p: photon.exposure(p, ALPHA/masses)['luminosity_fb_inv'] for p in (.5, .9)}
    rows = []
    for name, data in tracker['results'].items():
        for hypothesis in data['models']:
            cap = hypothesis['sum_of_larger_rate_plus_mc_se_fb']
            tests = {}
            if cap < model.s4:
                tests = {r['target_power']: r['luminosity_fb_inv'] for r in optimized(
                    model, scenario, exposures, photon.p0, cap, [(masses, p) for p in (.5, .9)])}
            for p, standalone in photon_power.items():
                joint_exposure = tests.get(p)
                preferred = min(standalone, joint_exposure) if joint_exposure is not None else standalone
                rows.append(dict(working_point=name, shared_fraction=hypothesis['shared_fraction'],
                                 cap_fb=cap, power=p, joint_sufficient_fb_inv=joint_exposure,
                                 photon_sufficient_fb_inv=standalone, preferred_sufficient_fb_inv=preferred,
                                 design_months=1.2*preferred))
    return dict(scenario=scenario, rows=rows, null_mass_trials=masses,
                interpretation='Photon transfer and three heavy-flavour controls enter as in the joint '
                'size-controlled search. Each trial has a fixed false-positive budget. At the true mass '
                'we compare the joint and photon-only tests at design time before seeing collision data. '
                'When the instrumental cap spans the signal, the photon-only test suffices. '
                'Power assumes central true prompt backgrounds and zero true instrumental contributions.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--joint', type=Path, required=True)
    parser.add_argument('--tracker', type=Path, default=HIST/'fourlepton_controls/tracker.json')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(calculate(args.joint, args.tracker), indent=2, allow_nan=False)+'\n')
