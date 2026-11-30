"""Run independent background-only Born and box integrations with PYTHIA 5.6."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
from simulate import HERE, efficiencies, event_record


# GEM Fig. 12, PDF page 49 at 120 dpi, ordinate delta log10 = 1 per 380 px.
# Rows are [m, y_NLL, y_(Born+Box)], read at the printed 10-GeV ticks.
FIGURE_12 = np.array([[80,228,337.5],[90,279.5,397],[100,325,452.5],
                      [110,371,501.5],[120,414,547.5],[130,457,593.5],
                      [140,495,632.5],[150,532.5,673],[160,565.5,706.5]])
EDGES = np.arange(100.,161.,1.)


def sample(executable, ptmin, seed, events):
    columns, inclusive, diagnostics = event_record(executable,ptmin,seed,events)
    process, stage, mass, _, cone1, cone2, angle = columns
    if not np.isin(process, [18,114]).all():
        raise ValueError("Unexpected continuum process")
    iso, photon_id = efficiencies(mass,cone1,cone2)
    base = inclusive/events * (stage>=1) * iso
    selected = base*photon_id*angle
    scale = 10**np.interp(mass,FIGURE_12[:,0],(FIGURE_12[:,2]-FIGURE_12[:,1])/380.)
    weights = dict(born=selected*(process==18), box=selected*(process==114),
                   nll_isolated=base*scale, nll_identified=base*photon_id*scale,
                   nll_angular=selected*scale)
    return dict(seed=seed, generated=events, generator_ptmin_gev=ptmin,
                generated_fb=inclusive, bins_fb={name:np.histogram(mass,EDGES,weights=v)[0].tolist()
                                                for name,v in weights.items()},
                generator_diagnostics=diagnostics)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable",type=Path)
    parser.add_argument("--workers",type=int,default=4)
    parser.add_argument("--output",type=Path,default=HERE/"direct-runs.json.gz")
    parser.add_argument("--events",type=int,default=25000)
    args=parser.parse_args()
    if args.events<100 or args.workers<1:
        parser.error("Use a positive worker count and at least 100 events")
    configs=[(pt,211201+pt*100+i) for pt in (8,12) for i in range(8)]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        rows=list(pool.map(lambda t:sample(args.executable.resolve(),*t,args.events),configs))
    files=("continuum.f90","response.cc","simulate.py","simulate_direct.py")
    hashes={f:hashlib.sha256((HERE/f).read_bytes()).hexdigest() for f in files}
    result=dict(mass_edges_gev=EDGES.tolist(),source_sha256=hashes,runs=rows)
    args.output.write_bytes(gzip.compress((json.dumps(result,allow_nan=False)+"\n").encode(),mtime=0))
