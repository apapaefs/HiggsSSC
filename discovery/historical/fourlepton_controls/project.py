"""Reconstruct completed rare-background samples and aggregate source-level weights."""
import argparse
from collections import defaultdict
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

WINDOWS = ((120,130),(110,160))
CELLS = 140


def write_json(path, value):
    temp = path.with_suffix(".tmp")
    temp.write_text(json.dumps(value, separators=(",",":"), allow_nan=False)+"\n")
    temp.replace(path)


def read_spectra(path, n, normalization):
    rates, covariance = defaultdict(float), defaultdict(float)
    window_totals = {}
    for low, high in WINDOWS:
        window_totals[f"{low}-{high}"] = [0,0.,0.]
    with path.open() as stream:
        from itertools import groupby
        for _, group in groupby(csv.DictReader(stream), key=lambda r:r["source"]):
            sums = defaultdict(float)
            window = defaultdict(float)
            for r in group:
                mass = float(r["mass_gev"])
                if not 100 <= mass < 170:
                    continue
                c = (int(r["channel"])-1)*CELLS + math.floor((mass-100)*2)
                w = float(r["generator_weight"])*float(r["response_probability"])
                sums[c] += w
                for low, high in WINDOWS:
                    if low <= mass < high: window[f"{low}-{high}"] += w
            for c,v in sums.items():
                rates[c]+=v
                for d,w in sums.items():
                    if c<=d: covariance[c,d]+=v*w
            for k,v in window.items():
                row=window_totals[k]; row[0]+=1; row[1]+=v; row[2]+=v*v
    return dict(rates_fb=[[i,w*normalization] for i,w in sorted(rates.items())],
        source_covariance_fb2=[[i,j,v*normalization**2] for (i,j),v in sorted(covariance.items())],
        windows={k:dict(candidate_sources=a,selected_fb=b*normalization,
                        source_mc_se_fb=math.sqrt(c)*normalization) for k,(a,b,c) in window_totals.items()})


def summarize_controls(path, normalization):
    by_region = defaultdict(lambda: defaultdict(float))
    with path.open() as stream:
        for row in csv.DictReader(stream):
            mass=float(row["mass_gev"])
            for low,high in WINDOWS:
                if low<=mass<high:
                    key=(f"{low}-{high}",row["type"],row["visible_fraction"],int(row["channel"]))
                    by_region[key][int(row["source"])]+=float(row["weighted_hypotheses"])
    rows=[]
    for (win,region,frac,chan),sources in sorted(by_region.items()):
        rows.append(dict(window=win,region=region,visible_fraction=float(frac),channel=chan,
            source_events=len(sources),rate_or_coefficient_fb=sum(sources.values())*normalization,
            source_mc_se_fb=math.sqrt(sum(x*x for x in sources.values()))*normalization))
    return rows


def process(job, template, shower_script, gem, control):
    generation = json.loads((job/"generation.json").read_text())
    lhe = job/"process/Events/pilot/unweighted_events.lhe.gz"
    if hashlib.sha256(lhe.read_bytes()).hexdigest()!=generation["source_sha256"]:
        raise ValueError("Hard sample hash mismatch")
    # Each LO source has the same magnitude; the absolute XWGTUP convention varies between programs.
    # Herwig VarNegWeight carries the relative weights of accepted hard events.
    count=generation["generated"]
    seed=generation["seed"]+113
    shower=job/"shower"
    root=shower/"events/signal.root"
    marker=job/"shower-complete.json"
    if not marker.exists():
        if shower.exists(): raise FileExistsError(f"Unverified partial shower {shower}")
        subprocess.run([sys.executable,str(shower_script),str(lhe),str(template),str(shower),
                        "--seed",str(seed)],check=True)
        if not root.is_file(): raise RuntimeError("Missing completed ROOT file")
        write_json(marker,dict(source_sha256=generation["source_sha256"],root_sha256=hashlib.sha256(root.read_bytes()).hexdigest()))
    mark=json.loads(marker.read_text())
    if mark["source_sha256"]!=generation["source_sha256"] or mark["root_sha256"]!=hashlib.sha256(root.read_bytes()).hexdigest():
        raise ValueError("Shower/replay inputs disagree")
    selection=job/"gem.csv"
    result=subprocess.run([str(gem),str(root),str(seed+1),str(selection)],check=True,capture_output=True,text=True)
    weights=json.loads(result.stdout)
    entries=weights["entries"]
    if entries!=count:
        raise ValueError(f"Observed {entries} shower records for {count} hard events; check losses or retries")
    if not (math.isclose(weights["sumw"],entries,rel_tol=1e-7) and math.isclose(weights["sumw2"],entries,rel_tol=1e-7)):
        raise ValueError(f"Unexpected LO ROOT weight convention {weights}")
    norm=generation["cross_section_pb"]*1000/count
    selected=read_spectra(selection,count,norm)
    controls=job/"regions.csv"
    subprocess.run([str(control),str(root),str(seed+1),str(controls)],check=True)
    selected.update(generation=generation,shower=mark,shower_audit=weights,
                    region_coefficients=summarize_controls(controls,norm))
    write_json(job/"projection.json",selected)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for field in ("job","template","shower_script","gem","control"): p.add_argument(field,type=Path)
    a=p.parse_args()
    process(*(getattr(a,key).resolve() for key in ("job","template","shower_script","gem","control")))
