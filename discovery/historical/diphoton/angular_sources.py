"""Project frozen SSC continuum response records in the historical Collins–Soper angle."""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor,ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import sys
import tarfile

import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/"mass_scan/gem_range/projection"))
import nlo_packets
from fake_box import project_box
from baseline import verify_hash
from dijet import measure

ANGLE=np.linspace(0.,.7,8)
MODES={"nlo":nlo_packets.SAMPLES,"dijet":("bkg_dijet_double_fake",),"box":("bkg_loop_gg_aa",)}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kind",choices=MODES)
    parser.add_argument("release",type=Path)
    parser.add_argument("native",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--workers",type=int,default=3)
    a=parser.parse_args()
    by_digest=defaultdict(list)
    checked={}
    if a.kind in ("dijet","box"):
        for line in (a.release/"source-files.sha256").read_text().splitlines():
            checksum,relative=line.split("  ",1)
            path=a.release/relative
            if a.kind=="box":
                by_digest[checksum].append(path)
            elif relative.endswith("/pairs.csv"):
                checked[path]=checksum
    packets=a.release/"analysis/discovery/data/spectra.tar.gz"
    tasks=[]
    samples=MODES[a.kind]
    with tarfile.open(packets) as archive:
        for member in archive:
            if member.isfile() and member.name.startswith(("packets/prior/","packets/final/")):
                packet=json.load(archive.extractfile(member))
                if packet["sample"] in samples:
                    tasks.append((member.name,packet))
    identities=[p["independent_id"] for _,p in tasks]
    if not identities or len(set(identities))!=len(identities):
        raise ValueError("Missing or duplicate hard event sample")
    groups=defaultdict(list)
    if a.kind=="nlo":
        jobs=[(a.release/"sources",name,p,True,ANGLE) for name,p in tasks]
        with ProcessPoolExecutor(a.workers) as pool:
            for i,(mode,n,r,c,metadata) in enumerate(pool.map(nlo_packets.project_packet,jobs),1):
                groups[mode].append((n,r,c,metadata["independent_id"]))
                if i%25==0:
                    print(f"{i}/{len(jobs)} NLO packets",flush=True)
    elif a.kind=="dijet":
        jobs=[]
        for name,p in tasks:
            folder="sideband_20pct_20261120/fake_loop/dijet" if name.startswith("packets/final/") else "sideband_campaign_20261119/dijet"
            jobs.append((name,p,a.release/"sources"/folder,checked,ANGLE))
        with ThreadPoolExecutor(a.workers) as pool:
            for i,(ident,n,r,c) in enumerate(pool.map(measure,jobs),1):
                groups[samples[0]].append((n,r[0],c[0],ident))
                if i%25==0:
                    print(f"{i}/{len(jobs)} dijet packets",flush=True)
    else:
        for _,p in tasks:
            r,c=project_box(p,by_digest,a.release/"analysis",True,ANGLE)
            groups[p["stratum"]].append((p["generated_events"],r,c,p["independent_id"]))
    output=dict(edges=ANGLE,packet_sha256=hashlib.sha256(packets.read_bytes()).hexdigest())
    for mode,rows in groups.items():
        total=sum(n for n,*_ in rows)
        output[mode+"_events"]=total
        output[mode+"_rate"]=sum(n/total*r for n,r,c,k in rows)
        output[mode+"_cov"]=sum((n/total)**2*c for n,r,c,k in rows)
        output[mode+"_ids"]=np.asarray([k for n,r,c,k in rows])
        print(mode,total,len(rows),flush=True)
    if a.kind=="nlo":
        dy=json.loads((a.native/"diphoton_samples.json").read_text())["samples"]["bkg_dy_ee"]
        name=dy["var_file"]
        digest=json.loads((a.native/"dataset.json").read_text())["files"][name]["sha256"]
        verify_hash(a.native/name,digest)
        n=dy["shower_quality"]["attempted_events"]
        r,c=nlo_packets.project_tree(a.native/name,dy["cross_section_pb"]*dy["weight_scale"],n,
                                     dy["normalization_sum_weight"],None,True,ANGLE)
        output.update(bkg_dy_ee_rate=.988*r,bkg_dy_ee_cov=.988**2*c,bkg_dy_ee_events=n,
                      bkg_dy_ee_ids=np.array([digest]))
    np.savez_compressed(a.output,**output)


if __name__=="__main__":
    main()
