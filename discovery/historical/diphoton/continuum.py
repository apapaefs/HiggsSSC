"""Replay the archived continuum with the GEM angle and trigger, before the isolation transfer."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
from pathlib import Path
import sys
import tarfile

import numpy as np
from scipy.sparse import coo_matrix

PROJ=Path(__file__).resolve().parents[2]/"mass_scan/gem_range/projection"
sys.path.insert(0,str(PROJ))
import nlo_packets
from baseline import verify_hash


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("release",type=Path)
    p.add_argument("data",type=Path,help="SSC diphoton student native ROOT archive")
    p.add_argument("student",type=Path,help="Directory with loop box student npz/manifest")
    p.add_argument("output",type=Path)
    p.add_argument("--workers",type=int,default=14)
    a=p.parse_args()
    tasks=[]
    with tarfile.open(a.release/"analysis/discovery/data/spectra.tar.gz") as archive:
        for entry in archive:
            if entry.isfile() and entry.name.startswith(("packets/prior/","packets/final/")):
                rec=json.load(archive.extractfile(entry))
                if rec["sample"] in nlo_packets.SAMPLES:
                    tasks.append((a.release/"sources",entry.name,rec,True))
    ids=[t[2]["independent_id"] for t in tasks]
    if len(set(ids))!=len(tasks) or not tasks:
        raise ValueError("Duplicate or missing MC@NLO inputs")
    result={"edges":nlo_packets.EDGES}
    groups={}
    with ProcessPoolExecutor(a.workers) as pool:
        for name,n,r,c,rec in pool.map(nlo_packets.project_packet,tasks):
            half=int(hashlib.sha256(rec["independent_id"].encode()).hexdigest()[-1],16)%2
            groups.setdefault((name,half),[]).append((n,r,c,rec["independent_id"]))
    for name in nlo_packets.SAMPLES:
        for suffix,g in (("a",groups[name,0]),("b",groups[name,1]),("all",groups[name,0]+groups[name,1])):
            key=name+"_"+suffix
            n=sum(x[0] for x in g)
            result[key+"_rate"]=sum((k/n)*r for k,r,c,i in g)
            result[key+"_cov"]=sum((k/n)**2*c for k,r,c,i in g)
            result[key+"_events"]=n
            result[key+"_ids"]=np.asarray([i for k,r,c,i in g])
    native=json.loads((a.data/"diphoton_samples.json").read_text())["samples"]["bkg_dy_ee"]
    filename=native["var_file"]
    verify_hash(a.data/filename,json.loads((a.data/"dataset.json").read_text())["files"][filename]["sha256"])
    count=native["shower_quality"]["attempted_events"]
    r,c=nlo_packets.project_tree(a.data/filename,native["cross_section_pb"]*native["weight_scale"],
                                 count,native["normalization_sum_weight"],None,True)
    result.update(bkg_dy_ee_all_rate=.988*r,bkg_dy_ee_all_cov=.988**2*c,bkg_dy_ee_all_events=count)
    loop=json.loads((a.student/"manifest.json").read_text())["samples"]["bkg_loop_gg_aa"]
    path=a.student/loop["file"]
    verify_hash(path,loop["sha256"])
    with np.load(path,allow_pickle=False) as data:
        v=data["variables"]
        keep=(v[:,-1]>=2)&(v[:,0]>=70)&(v[:,0]<170)
        x=v[keep]
        angle=2*x[:,1]*x[:,3]*np.sinh(x[:,2]-x[:,4])/(x[:,0]*np.hypot(x[:,0],x[:,7]))
        keep[keep]=np.abs(angle)<.7
        bins=(v[keep,0]-70).astype(int)
        _,row=np.unique(data["sourceevent"].ravel()[keep],return_inverse=True)
        mat=coo_matrix((.988*1000*data["weight_pb"].ravel()[keep],(row,bins)),shape=(row.max()+1,100)).tocsr()
        result["bkg_loop_gg_aa_all_rate"]=np.asarray(mat.sum(axis=0)).ravel()
        result["bkg_loop_gg_aa_all_cov"]=(mat.T@mat).toarray()
        result["bkg_loop_gg_aa_all_events"]=loop["generated_sources"]
    np.savez_compressed(a.output,**result)

if __name__=="__main__":
    main()
