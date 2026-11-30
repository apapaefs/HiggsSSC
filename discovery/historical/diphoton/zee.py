"""Measure the Z-region dielectron template in two disjoint subsets of the SSC archive."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import uproot


def measure(directory):
    meta = json.loads((directory/"diphoton_samples.json").read_text())["samples"]["bkg_dy_ee"]
    name = meta["var_file"]
    expected = json.loads((directory/"dataset.json").read_text())["files"][name]["sha256"]
    path = directory/name
    with path.open("rb") as f:
        digest = hashlib.sha256()
        for block in iter(lambda: f.read(1 << 20), b""):
            digest.update(block)
        if digest.hexdigest() != expected:
            raise ValueError("Dielectron template checksum failed")
    scale = 1000*.988*meta["cross_section_pb"]*meta["weight_scale"]/meta["normalization_sum_weight"]
    with uproot.open(path) as f:
        data = f["Data2"].arrays(["variables","sourceevent","eventweight"],library="np",how=dict)
    v = data["variables"]
    use = (v[:,9] >= 2) & (v[:,0] >= 70) & (v[:,0] < 170)
    keep = v[use]
    m = keep[:,0]
    cos = 2*keep[:,1]*keep[:,3]*np.sinh(keep[:,2]-keep[:,4])/(m*np.hypot(m,keep[:,7]))
    if np.any(np.abs(cos)>1.000001):
        raise ValueError("Invalid diphoton angle")
    keep = np.abs(cos) < .7
    m = m[keep]
    source = data["sourceevent"].reshape(-1)[use][keep]
    w = data["eventweight"].reshape(-1)[use][keep]*scale
    near_z = np.abs(m-91.1876) <= 10
    # Undo only the known mass-dependent veto, applied to both electrons.
    loose = np.where(near_z, (.020/.0015)**2, 1.)*w
    def estimate(mask, weights):
        s, idx = np.unique(source[mask],return_inverse=True)
        grouped = np.bincount(idx, weights=weights[mask])
        return [float(grouped.sum()),float(np.linalg.norm(grouped)),len(s)]
    windows = {}
    for region, mask in (("near_z",near_z),("higgs_120_130",(m>=120)&(m<130))):
        windows[region] = {"nominal":estimate(mask,w),"loose_electron_veto":estimate(mask,loose)}
        for half in (0,1):
            windows[region][f"parity_{half}"] = estimate(mask&(source%2==half),2*w)
    edges=np.arange(70.,171.)
    rows = {}
    for i in (0,1):
        rows[str(i)] = np.histogram(m[source%2==i],edges,weights=2*w[source%2==i])[0].tolist()
    return dict(input_sha256=expected, sample="Drell-Yan dielectron double fake",mass_edges_gev=edges.tolist(),
                columns=["fb","source_mc_se_fb","contributing_sources"],windows=windows,
                half_spectra_fb=rows)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    args.output.write_text(json.dumps(measure(args.directory),indent=2,allow_nan=False)+"\n")
