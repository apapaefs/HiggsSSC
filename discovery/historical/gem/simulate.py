"""Generate independent PYTHIA 5.6 signal templates for the GEM photon checks."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
NOISE_FILE = HERE.parents[1]/"mass_scan/gem_range/lepton_tag/background_mc/zee_audit/selection/noise.py"
sys.path.insert(0,str(NOISE_FILE.parent))
from noise import pass_probability
MASSES = (80, 90, 100, 110, 120, 125, 130, 140, 150, 160)
BINS = np.linspace(-10., 10., 81)


def event_record(executable, setting, seed, events):
    run = subprocess.run([str(executable), str(setting), str(seed), str(events)],
                         capture_output=True, text=True, check=True)
    lines = run.stdout.splitlines()
    rates = [l.split() for l in lines if l.startswith("RATE ")]
    if len(rates) != 1 or list(map(int, rates[0][1:4])) != [setting, seed, events]:
        raise ValueError(f"Incomplete generation for setting {setting}, seed {seed}")
    pairs = np.loadtxt(io.StringIO("\n".join(l[5:] for l in lines if l.startswith("PAIR "))))
    if pairs.shape != (events, 7) or not np.isfinite(pairs).all():
        raise ValueError(f"Incomplete photon record for setting {setting}, seed {seed}")
    diagnostics = [l.strip() for l in lines if "Error type" in l or "Warning type" in l]
    return pairs.T, float(rates[0][4]), diagnostics


def efficiencies(energy_mass, first_cone, second_cone):
    isolation = pass_probability(first_cone,.45)*pass_probability(second_cone,.45)
    identification = (.90 * np.where(np.abs(energy_mass - 91.1876) < 10., .86, .96))**2
    return isolation, identification


def simulate(executable, mass, seed, events):
    columns, lo, diagnostics = event_record(executable, mass, seed, events)
    process, stage, energy_mass, pointing_mass, first_cone, second_cone, pass_angle = columns
    cone_probability, id_weight = efficiencies(energy_mass, first_cone, second_cone)
    if not np.isin(process, [3, 102, 123, 124]).all() or not ((cone_probability>=0)&(cone_probability<=1)).all():
        raise ValueError("Invalid process or isolation probability")
    # PYTHIA's PARI(1) is in mb and includes the enforced gamma-gamma branching fraction.
    weight = np.where(process == 102, 1.5, 1.) * lo / events
    geometric = weight * (stage >= 1)
    isolated = geometric * cone_probability
    # Link the paired photon efficiency and electron-veto working point; the
    # +/-10 GeV definition of 'near the Z' is the existing SSC convention.
    identified = isolated * id_weight
    selected = identified * pass_angle
    no_noise = weight * (stage >= 3) * id_weight
    widths = (0.66, 0.69, 0.79, 0.79, 0.84, 0.85, 0.86, 0.91, 0.93, 0.99)
    half_window = 2 * widths[MASSES.index(mass)]
    rates_fb = dict(lo=lo, inclusive=weight.sum(), geometric=geometric.sum(),
                    isolated=isolated.sum(), identified=identified.sum(), angular=selected.sum(),
                    triggered=.988*selected.sum(), angular_without_cone_noise=no_noise.sum(),
                    window=selected[np.abs(energy_mass-mass)<half_window].sum(),
                    correct_vertex_window=.95*selected[np.abs(energy_mass-mass)<half_window].sum())

    def histogram(reconstructed):
        values, _ = np.histogram(reconstructed-mass, BINS, weights=selected)
        return dict(bins_fb=values.tolist(), underflow_fb=selected[reconstructed<mass+BINS[0]].sum(),
                    overflow_fb=selected[reconstructed>mass+BINS[-1]].sum())

    def core(reconstructed):
        # Measure the central 68.27% half-width. Unlike an untruncated RMS,
        # this is stable when a few generated Higgs events lie far off shell.
        keep = selected>0
        order = np.argsort(reconstructed[keep])
        x, w = reconstructed[keep][order], selected[keep][order]
        q = np.interp([.158655254,.841344746], (w.cumsum()-.5*w)/w.sum(), x)
        return float((q[1]-q[0])/2.)

    return dict(mass_gev=mass, seed=seed, generated=events, rates_fb=rates_fb,
                core_width_gev=core(energy_mass), pointing_width_gev=core(pointing_mass),
                energy_hist=histogram(energy_mass), pointing_hist=histogram(pointing_mass),
                generator_diagnostics=diagnostics)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("--output", type=Path, default=HERE/"signal-runs.json.gz")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--events", type=int, default=5000)
    parser.add_argument("--replicas", type=int, default=6)
    args = parser.parse_args()
    if args.events<100 or args.workers<1 or args.replicas<2:
        parser.error("Use at least 100 events, two independent seeds and a positive worker count")
    configs = [(m, 432000+1000*m+i) for m in MASSES for i in range(args.replicas)]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        runs = list(pool.map(lambda cfg: simulate(args.executable.resolve(), *cfg, args.events), configs))
    repo = HERE.parents[2]
    inputs = [HERE/"higgs.f90", HERE/"response.cc", HERE/"simulate.py", NOISE_FILE,
              repo/"hgammagamma/LOAnalysis/Code/HwSimPostAnalysis_gammagamma_SSC.cc",
              repo/"discovery/mass_scan/gem_range/lepton_tag/background_mc/zee_audit/selection/herwig_cells.cc"]
    source_hashes = {str(f.relative_to(repo)):hashlib.sha256(f.read_bytes()).hexdigest() for f in inputs}
    output = dict(sqrts_tev=40, source_sha256=source_hashes, mass_offset_edges_gev=BINS.tolist(), runs=runs)
    args.output.write_bytes(gzip.compress((json.dumps(output, allow_nan=False)+"\n").encode(), mtime=0))


if __name__ == "__main__":
    main()
