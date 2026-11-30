"""Project the outgoing flavours of a Born QCD dijet onto the GEM angular selection."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import importlib.metadata
import json
import os
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "lhc"))
from born_transfer import detector_acceptance, rate_vector


def replica(job):
    import pythia8mc
    seed, count = job
    gen = pythia8mc.Pythia("", False)
    for setting in ("Print:quiet = on", "Next:numberShowEvent = 0", "Next:numberShowInfo = 0",
                    "Next:numberShowProcess = 0", "Next:numberCount = 0", "Tune:pp = 14",
                    "PDF:pSet = 13", "Beams:eCM = 40000", "PhaseSpace:mHatMin = 70",
                    "PhaseSpace:mHatMax = 170", "PhaseSpace:pTHatMin = 18", "PartonLevel:all = off",
                    "HadronLevel:all = off", "Random:setSeed = on", f"Random:seed = {seed}",
                    "HardQCD:all = on"):
        if not gen.readString(setting):
            raise ValueError(setting)
    if not gen.init():
        raise RuntimeError("PYTHIA initialization failed")
    sums = np.zeros((100, 2))
    for _ in range(count):
        if not gen.next():
            raise RuntimeError("Failed to generate a hard event")
        outgoing = [p for p in gen.process if p.isFinal()]
        if len(outgoing) != 2:
            raise ValueError("Expected a two-body hard state")
        if not detector_acceptance(outgoing, "SSC"):
            continue
        if abs(np.tanh((outgoing[0].y() - outgoing[1].y()) / 2)) >= .7:
            continue
        mass = gen.infoPython().mHat()
        if 70 <= mass < 170:
            sums[int(mass-70)] += rate_vector("dijet", [abs(p.id()) for p in outgoing], mass)
    return sums * gen.infoPython().sigmaGen() / count


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, default=HERE / "flavour-transfer.json")
    p.add_argument("--replicas", type=int, default=12)
    p.add_argument("--events", type=int, default=50000)
    p.add_argument("--workers", type=int, default=6)
    args = p.parse_args()
    xml_dir = importlib.metadata.distribution("pythia8mc").locate_file("share/Pythia8/xmldoc")
    if (xml_dir/"Index.xml").is_file():
        os.environ.setdefault("PYTHIA8DATA", str(xml_dir))
    seeds = list(range(734711,734711+args.replicas))
    with ProcessPoolExecutor(args.workers) as pool:
        data = np.asarray(list(pool.map(replica, [(s,args.events) for s in seeds])))
    ranges = [(70,170),(120,130)] + [(lo,lo+10) for lo in range(70,170,10)]
    stats = []
    for lo,hi in ranges:
        by_replica = data[:,lo-70:hi-70].sum(axis=1)
        all_quark, mixed = by_replica.mean(axis=0)
        ratio = mixed/all_quark
        error = np.std(by_replica[:,1]-ratio*by_replica[:,0], ddof=1)/np.sqrt(len(seeds))/all_quark
        stats.append(dict(lo=lo, hi=hi, mixed_over_quark=ratio, mc_se=error))
    args.output.write_text(json.dumps(dict(pythia="8.318",seeds=seeds,events_per_seed=args.events,
        selection="GEM photon fiducial cuts, absolute Born-frame cosine below 0.7",
        ranges=stats),indent=2)+"\n")


if __name__ == "__main__":
    main()
