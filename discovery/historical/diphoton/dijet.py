"""GEM angular selection and jet-flavour alternatives in independent SSC dijet packets."""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import hashlib
import io
import json
from pathlib import Path
import tarfile

import numpy as np
from scipy.sparse import coo_matrix

EDGES=np.arange(70.,171.)
VARIANTS=["previous_all_quark", "gem_matched", "gem_all_quark", "gem_all_gluon", "gem_twice_matched"]
N=len(EDGES)-1


def read(path, checksum):
    raw=path.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=checksum:
        raise ValueError(f"Corrupt source {path}")
    return raw


def measure(task):
    name,p,folder,checks,*options=task
    angle_edges=options[0] if options else None
    nbin=N if angle_edges is None else len(angle_edges)-1
    nvariant=len(VARIANTS) if angle_edges is None else 1
    size=p["generated_events"]
    rate=np.zeros((nvariant,nbin))
    covariance=np.zeros((nvariant,nbin,nbin))
    if size!=sum(s["events"] for s in p["shards"]):
        raise ValueError("Invalid packet exposure "+name)
    for shard in p["shards"]:
        path=folder/shard["path"]
        r=json.loads(read(path,shard["sha256"]))
        if (r["generated_events"],r["generator_seed"])!=(shard["events"],shard["seed"]):
            raise ValueError("Wrong shard "+str(path))
        parts=[(path.parent,r)]
        if "components" in r:
            parts=[]
            for info in r["components"].values():
                sub=folder/info["path"]
                meta=json.loads(read(sub,info["sha256"]))
                if meta["generated_events"]!=info["size"]:
                    raise ValueError("Incomplete repaired shard")
                parts.append((sub.parent,meta))
            if sum(v["generated_events"] for _,v in parts)+r["zero_response_native_aborts"]!=shard["events"]:
                raise ValueError("Missing repaired source intervals")
        for directory,meta in parts:
            path=directory/"pairs.csv"
            raw=read(path,checks[path])
            cols=np.loadtxt(io.BytesIO(raw),delimiter=",",skiprows=1,usecols=(0,2,3,4,5,6,7,8,9,10,13),ndmin=2)
            if not len(cols):
                continue
            ids,f1,f2,fq,fg,m,pt1,eta1,pt2,eta2,qt=cols.T
            if np.any(ids!=ids.astype(int)) or ids.min()<0 or ids.max()>=meta["generated_events"]:
                raise ValueError("Invalid source collision")
            low,high=(EDGES[0],EDGES[-1]) if angle_edges is None else (80.,160.)
            keep=(m>=low)&(m<high)
            m=m[keep]
            idx=np.searchsorted(EDGES,m,side="right")-1
            _,events=np.unique(ids[keep],return_inverse=True)
            if not len(events):
                continue
            # The massless Collins–Soper definition uses both photon transverse momenta.
            angle=np.abs(2*pt1[keep]*pt2[keep]*np.sinh(eta1[keep]-eta2[keep])/(m*np.hypot(m,qt[keep])))
            if angle.max()>1.000001:
                raise ValueError("Unphysical dijet angle")
            # Apply the 98.8% event trigger once for GEM variations. The original
            # project all-quark pair sum used no angular or trigger requirement.
            gem=(angle<.7)*.988
            matched=f1[keep]*f2[keep]
            probs=[fq[keep]**2,gem*matched,gem*fq[keep]**2,gem*fg[keep]**2,
                   gem*np.minimum(2*matched,np.minimum(f1[keep],f2[keep]))]
            if angle_edges is not None:
                mask=angle<.7
                if not np.any(mask):
                    continue
                idx=np.searchsorted(angle_edges,angle[mask],side="right")-1
                events=events[mask]
                probs=[(gem*matched)[mask]]
            for i,prob in enumerate(probs):
                w=prob*meta["sigma_nb"]*1.e6/size
                matrix=coo_matrix((w,(events,idx)),shape=(events.max()+1,nbin)).tocsr()
                rate[i]+=np.asarray(matrix.sum(axis=0)).ravel()
                covariance[i]+=(matrix.T@matrix).toarray()
    if angle_edges is None:
        ref=p.get("rate_fb",p.get("rates_fb"))
        np.testing.assert_allclose(rate[0,35:90],ref,rtol=1.e-9,atol=1.e-9)
        np.testing.assert_allclose(covariance[0,35:90,35:90],p["covariance_fb2"],rtol=1.e-9,atol=1.e-9)
    return p["independent_id"],size,rate,covariance


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--workers",type=int,default=12)
    a=parser.parse_args()
    sums={}
    for line in (a.release/"source-files.sha256").read_text().splitlines():
        digest,relative=line.split("  ",1)
        if relative.endswith("/pairs.csv"):
            sums[a.release/relative]=digest
    tasks=[]
    with tarfile.open(a.release/"analysis/discovery/data/spectra.tar.gz") as bundle:
        for member in bundle:
            if not member.isfile() or not member.name.startswith(("packets/prior/","packets/final/")):
                continue
            p=json.load(bundle.extractfile(member))
            if p["sample"]!="bkg_dijet_double_fake":
                continue
            base="sideband_20pct_20261120/fake_loop/dijet" if member.name.startswith("packets/final/") else "sideband_campaign_20261119/dijet"
            tasks.append((member.name,p,a.release/"sources"/base,sums))
    if not tasks or len({x[1]["independent_id"] for x in tasks})!=len(tasks):
        raise ValueError("Missing or duplicate independent packets")
    groups=defaultdict(list)
    with ThreadPoolExecutor(a.workers) as pool:
        for identifier,n,rate,cov in pool.map(measure,tasks):
            # Assign whole independent integrations to held-out halves.
            half=int(hashlib.sha256(identifier.encode()).hexdigest()[-1],16)%2
            groups[half].append((identifier,n,rate,cov))
    output=dict(edges=EDGES,variants=VARIANTS)
    for label,group in (("a",groups[0]),("b",groups[1]),("all",groups[0]+groups[1])):
        n=sum(x[1] for x in group)
        output[label+"_rate"]=sum(r*(k/n) for _,k,r,_ in group)
        output[label+"_cov"]=sum(c*(k/n)**2 for _,k,_,c in group)
        output[label+"_events"]=n
        output[label+"_ids"]=np.array([x[0] for x in group])
    np.savez_compressed(a.output,**output)

if __name__=="__main__":
    main()
