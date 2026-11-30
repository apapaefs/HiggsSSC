"""Generate independent leading-order hard cross sections for a diphoton composition diagnostic."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import importlib.metadata
import math
import os
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ENERGIES = (7, 8, 40)
SWITCHES = {
    "prompt": ["PromptPhoton:ffbar2gammagamma", "PromptPhoton:gg2gammagamma"],
    "photon_jet": ["PromptPhoton:qg2qgamma", "PromptPhoton:qqbar2ggamma", "PromptPhoton:gg2ggamma"],
    "dijet": ["HardQCD:all"],
    "dielectron": ["WeakSingleBoson:ffbar2gmZ"],
}
# Both response choices use the same documented GEM probabilities.
KINEMATICS = ("ATLAS", "SSC")
FLAVOUR = ("all_quark_dijet", "outgoing_flavour")
MASS_KNOTS = (80, 100, 120, 140, 160)
QUARK = (4.1e-4, 3.9e-4, 3.7e-4, 3.6e-4, 3.4e-4)
GLUON = (1.2e-4, 1.1e-4, 1.0e-4, .91e-4, .83e-4)


def detector_acceptance(particles, cut):
    pts = sorted((p.pT() for p in particles), reverse=True)
    etas = tuple(abs(p.eta()) for p in particles)
    if cut == "ATLAS":
        return pts[0] > 40 and pts[1] > 30 and all(e < 2.37 and not 1.37 <= e < 1.52 for e in etas)
    return pts[1] >= 20 and all(.1 < e < 2.5 and not 1.01 < e < 1.16 for e in etas)


def rate_vector(component, ids, mass):
    """Return the nominal fake probabilities for the two flavour prescriptions."""
    near_z = abs(mass - 91.1876) < 10
    photon = .90 * (.86 if near_z else .96)
    if component == "prompt":
        return np.full(2, photon**2)
    if component == "dielectron":
        return np.full(2, (.90 * (.0015 if near_z else .020))**2)
    q = np.interp(mass, MASS_KNOTS, QUARK)
    g = np.interp(mass, MASS_KNOTS, GLUON)
    fake_rates = [g if i == 21 else q for i in ids if i != 22]
    if component == "photon_jet":
        return np.full(2, photon * fake_rates[0])
    return np.array([q*q, math.prod(fake_rates)])


def generate(job):
    import pythia8mc

    energy, component, seed, events = job
    generator = pythia8mc.Pythia("", False)
    settings = [
        "Print:quiet = on", "Next:numberShowEvent = 0", "Next:numberShowInfo = 0",
        "Next:numberShowProcess = 0", "Next:numberCount = 0", "Tune:pp = 14",
        "PDF:pSet = 13", f"Beams:eCM = {energy * 1000}", "PhaseSpace:mHatMin = 100",
        "PhaseSpace:mHatMax = 160", "PhaseSpace:pTHatMin = 18", "PartonLevel:all = off",
        "HadronLevel:all = off", "Random:setSeed = on", f"Random:seed = {seed}",
        *[f"{switch} = on" for switch in SWITCHES[component]],
    ]
    if component == "dielectron":
        settings += ["23:onMode = off", "23:onIfMatch = 11 -11"]
    for setting in settings:
        if not generator.readString(setting):
            raise ValueError(setting)
    if not generator.init():
        raise RuntimeError(f"Initialisation failed: {job}")

    sums = np.zeros((2, 2, 60))
    for _ in range(events):
        if not generator.next():
            raise RuntimeError(f"Generation failed: {job}")
        info = generator.infoPython()
        if info.weight() != 1:
            raise ValueError("This calculation assumes unweighted hard events.")
        mass = info.mHat()
        if not 100 <= mass < 160:
            raise ValueError(f"Hard mass outside the generation interval: {mass}")
        outgoing = [p for p in generator.process if p.isFinal()]
        ids = [abs(p.id()) for p in outgoing]
        if len(ids) != 2 or component == "photon_jet" and ids.count(22) != 1:
            raise ValueError((component, ids))
        if component == "dijet" and not all(i in (1, 2, 3, 4, 5, 21) for i in ids):
            raise ValueError((component, ids))
        if component == "prompt" and ids != [22, 22]:
            raise ValueError((component, ids))
        if component == "dielectron" and ids != [11, 11]:
            raise ValueError((component, ids))
        row = int(mass - 100)
        weight = rate_vector(component, ids, mass)
        for c, cut in enumerate(KINEMATICS):
            if detector_acceptance(outgoing, cut):
                sums[c, :, row] += weight

    sigma_pb = generator.infoPython().sigmaGen() * 1e9
    return sums * sigma_pb / events


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--events", type=int, default=30000, help="Events per process, energy and replica")
    parser.add_argument("--replicas", type=int, default=8)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--output", type=Path, default=HERE / "born-transfer.npz")
    args = parser.parse_args()
    if args.events < 1 or args.replicas < 2 or args.workers < 1:
        parser.error("Use positive counts and at least two independent replicas.")
    dist = importlib.metadata.distribution("pythia8mc")
    if dist.version != "8.318.3":
        parser.error("Install pythia8mc==8.318.3 to reproduce the transfer benchmark.")
    xml_dir = dist.locate_file("share/Pythia8/xmldoc")
    if (xml_dir / "Index.xml").is_file():
        os.environ.setdefault("PYTHIA8DATA", str(xml_dir))
    jobs = [(energy, sample, 598477 + i*10000 + j*1000 + r, args.events)
            for i, energy in enumerate(ENERGIES)
            for j, sample in enumerate(SWITCHES)
            for r in range(args.replicas)]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        rates = list(pool.map(generate, jobs))
    shape = (len(ENERGIES), len(SWITCHES), args.replicas, len(KINEMATICS), len(FLAVOUR), 60)
    np.savez_compressed(args.output, rates_pb=np.array(rates).reshape(shape),
                        energies_tev=ENERGIES, processes=list(SWITCHES), kinematics=KINEMATICS,
                        flavour=FLAVOUR, mass_edges_gev=np.arange(100, 161), version=dist.version,
                        events_per_replica=args.events, seeds=[job[2] for job in jobs])


if __name__ == "__main__":
    main()
