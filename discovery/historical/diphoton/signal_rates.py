"""Measure 125 GeV signal yields and source-event covariances in independent stable-Higgs runs."""
import argparse
import csv
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
DISCOVERY = HERE.parents[1]
sys.path.insert(0, str(DISCOVERY / "mass_scan/gem_range/lepton_tag/background_mc/zee_audit/selection"))
from noise import pass_probability

BR = .00227
EDGES = np.arange(70., 171.)
STAGES = ("fiducial", "isolated", "photon_id", "angular", "trigger", "window",
          "modern", "modern_window", "no_cone_noise", "one_percent_leakage")
FLAVOURS = {"4e", "4mu", "2e2mu"}


def measurements(x):
    m = x["mass"]
    fid = (m > 0).astype(float)
    a, b = x["iso1"], x["iso2"]
    iso = fid * pass_probability(a, .45) * pass_probability(b, .45)
    efficiency = (.90 * np.where(np.abs(m-91.1876) <= 10., .86, .96))**2
    identified = iso * x["cluster"] * efficiency
    angle = x["abscos"] < .7
    event = identified * angle * .988
    alt = fid * efficiency * x["cluster"] * angle * .988
    return np.column_stack([fid, iso, identified, identified*angle, event,
                            event*(np.abs(m-125.)<1.7), x["modern_id"],
                            x["modern_id"]*(np.abs(x["modern_mass"]-125.)<1.7),
                            alt*(a<5.)*(b<5.),
                            alt*pass_probability(a+.01*x["pt1"],.45)*pass_probability(b+.01*x["pt2"],.45)])


def fractions(response, weight, total, sumsq):
    # All source attempts enter the denominator. Lost showers have zero response.
    mean = weight @ response / total
    second = response.T @ (weight[:, None]**2 * response)
    moment = (weight**2) @ response
    cov = (second - np.outer(mean,moment) - np.outer(moment,mean) + np.outer(mean,mean)*sumsq)/total**2
    return mean, cov


def project(events):
    rates = json.loads((DISCOVERY/"gem_signal/inputs/mode_rates.json").read_text())["modes"]
    with np.load(events,allow_pickle=False) as f:
        meta = json.loads(str(f["metadata"]))
        rows = f["values"]
        columns = f["columns"].tolist()
    by_parent = {}
    start = 0
    for s in meta:
        x = rows[start:start+s["saved"]]
        start += len(x)
        by_parent.setdefault(s["parent"], []).append((s,x))
    if start != len(rows):
        raise ValueError("Number of rows disagrees with shower receipts")
    stages = {}
    spectra = {}
    covs = {}
    for mode, record in rates.items():
        vals = []
        for flavour in sorted(FLAVOURS):
            parts = by_parent.pop("signal_"+mode+"_"+flavour)
            data = dict(zip(columns,np.concatenate([x for _,x in parts]).T))
            weight = np.concatenate([x[:,columns.index("weight")]*s["weight_scale"] for s,x in parts])
            denom = sum(s["signed_attempted"]*s["weight_scale"] for s,_ in parts)
            sumsq = sum(s["w2"]*s["weight_scale"]**2 for s,_ in parts)
            n = sum(s["n"] for s,_ in parts)
            a = measurements(data)
            entries = [a]
            values = np.arange(len(weight))
            for name, probability in (("mass",a[:,STAGES.index("trigger")]), ("modern_mass",data["modern_id"])):
                indices = np.searchsorted(EDGES, data[name], side="right")-1
                selected = (indices>=0)&(indices<len(EDGES)-1)
                hist = np.zeros((len(weight),len(EDGES)-1))
                hist[values[selected],indices[selected]] = probability[selected]
                entries.append(hist)
            mean, covariance = fractions(np.column_stack(entries),weight,denom,sumsq)
            vals.append((n,len(weight),mean,covariance))
        count=sum(v[0] for v in vals)
        scale = 1000*BR*record["cross_section_pb"]
        mean = sum(n/count * v for n,_,v,_ in vals)
        cov = sum((n/count)**2 * c for n,_,_,c in vals)
        size = len(STAGES)
        stages[mode] = dict(production_pb=record["cross_section_pb"], generated=count,
                            saved=sum(v[1] for v in vals), branching_fraction=BR,
                            acceptance=dict(zip(STAGES,mean[:size].tolist())),
                            rates_fb=dict(zip(STAGES,(mean[:size]*scale).tolist())),
                            mc_error_fb=dict(zip(STAGES,(np.sqrt(np.maximum(0.,np.diag(cov)[:size]))*scale).tolist())))
        spectra[mode] = mean[size:].reshape(2,-1)*scale
        covs[mode] = cov*scale**2
    if by_parent:
        raise ValueError("Unexpected parent inputs")
    return stages, spectra, covs


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("events",type=Path)
    p.add_argument("output",type=Path)
    args=p.parse_args()
    d=args.output
    d.mkdir(parents=True,exist_ok=True)
    stages,spectra,covs=project(args.events)
    (d/"mode-rates.json").write_text(json.dumps(stages,indent=2,allow_nan=False)+"\n")
    with (d/"signal-spectra.csv").open("w",newline="") as f:
        writer=csv.writer(f)
        writer.writerow(["selection","low_gev","high_gev",*stages])
        for j,label in enumerate(("gem_approximation","modern")):
            for i,(lo,hi) in enumerate(zip(EDGES[:-1],EDGES[1:])):
                writer.writerow([label,lo,hi,*[spectra[k][j,i] for k in stages]])
    # Axes are the cutflow followed by the two sets of 100 mass bins in CSV order.
    np.savez_compressed(d/"signal-covariance.npz",stages=STAGES,edges=EDGES,**covs)


if __name__=="__main__":
    main()
