"""Compare disjoint quark-continuum shower samples across the four-lepton search."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.stats import chi2

HERE=Path(__file__).resolve().parent
EDGES=np.arange(110.,160.01,5.)


def rates(sample,edges):
    n=len(EDGES)-1
    rates=np.zeros(n)
    cov=np.zeros((n,n))
    centers=.5*(edges[:-1]+edges[1:])
    def group(cell):
        return np.searchsorted(EDGES,centers[cell%len(centers)],side="right")-1
    for cell,w in sample["rates_fb"]:
        i=group(cell)
        if 0<=i<n:
            rates[i]+=w
    for a,b,w in sample["source_covariance_fb2"]:
        i,j=group(a),group(b)
        if 0<=i<n and 0<=j<n:
            cov[i,j]+=w
            if a!=b:
                cov[j,i]+=w
    return rates,cov


def compare(prefix,full):
    pilot=json.loads(prefix.read_text())
    final=json.loads(full.read_text())
    edges=np.array(final["mass_edges_gev"])
    if pilot["manifest_sha256"]!=final["manifest_sha256"] or pilot["flavours"]!=final["flavours"]:
        raise ValueError("The prefix and complete projections must use the same event archive")
    np.testing.assert_array_equal(pilot["mass_edges_gev"],edges)
    original={s["sample"]:s for s in final["samples"]}
    pairs={}
    for s in pilot["samples"]:
        if not s.get("prefix"):
            continue
        name=s["sample"]
        ref=original[name]
        if s["shower_sha256_from_archive"]!=ref["shower_sha256_from_archive"]:
            raise ValueError("Changed source for "+name)
        w=s["prefix"]["sampling_factor"]
        if w<=1 or not np.isclose(w,s["shower_entries"]/s["evaluated_shower_entries"]):
            raise ValueError("Missing disjoint complement for "+name)
        a,va=rates(s,edges)
        total,vt=rates(ref,edges)
        scale=1/(1-1/w)
        b=scale*(total-a/w)
        vb=scale**2*(vt-va/w**2)
        if np.linalg.eigvalsh(vb).min() < -1e-10*max(1.,np.diag(vb).max()):
            raise ValueError("Subtracted event covariance is not positive semidefinite")
        pairs[name]=(a,b,va,vb)
    return pairs


def halves(packet):
    with np.load(packet,allow_pickle=False) as f:
        archive=json.loads(str(f["metadata"]))
        rows=f["candidates"]
    rows=rows[(rows["mass_gev"]>=EDGES[0])&(rows["mass_gev"]<EDGES[-1])]
    pairs={}
    for index,s in enumerate(archive["samples"]):
        if not s.get("prefix"):
            continue
        n=s["evaluated_shower_entries"]
        if n%2 or s["prefix"]["first_source"]!=0 or s["prefix"]["stop_source"]!=n:
            raise ValueError("Expected a consecutive, even fixed subsample")
        part=rows[rows["sample"]==index]
        projected=[]
        for low,high in ((0,n//2),(n//2,n)):
            subset=part[(part["source"]>=low)&(part["source"]<high)]
            ids,indices=np.unique(subset["source"],return_inverse=True)
            bins=np.searchsorted(EDGES,subset["mass_gev"],side="right")-1
            vectors=coo_matrix((2*subset["rate_fb"],(indices,bins)),shape=(len(ids),len(EDGES)-1)).tocsr()
            projected.append((np.asarray(vectors.sum(axis=0)).ravel(),(vectors.T@vectors).toarray()))
        (a,va),(b,vb)=projected
        pairs[s["sample"]]=(a,b,va,vb)
    return pairs


def write(pairs,output,stem):
    if len(pairs)!=3:
        raise ValueError("Expected three disjoint flavour-specific quark samples")
    pairs["all_qq"]=tuple(np.sum(v,axis=0) for v in zip(*pairs.values()))
    rows=[]
    tests={}
    for name,(a,b,va,vb) in pairs.items():
        delta=a-b
        covariance=va+vb
        rank=int(np.linalg.matrix_rank(covariance,hermitian=True))
        stat=float(delta@np.linalg.pinv(covariance,hermitian=True)@delta)
        se=np.sqrt(max(0.,covariance.sum()))
        tests[name]=dict(chi_square=stat,degrees_of_freedom=rank,p_value=chi2.sf(stat,rank),
                         first_fb=a.sum(),first_mc_se_fb=np.sqrt(va.sum()),complement_fb=b.sum(),
                         complement_mc_se_fb=np.sqrt(vb.sum()),integral_pull=delta.sum()/se if se else None)
        for i,(lo,hi) in enumerate(zip(EDGES[:-1],EDGES[1:])):
            se=np.sqrt(max(0.,covariance[i,i]))
            rows.append(dict(process=name,low_gev=lo,high_gev=hi,first_fb=a[i],first_mc_se_fb=np.sqrt(max(0.,va[i,i])),
                             complement_fb=b[i],complement_mc_se_fb=np.sqrt(max(0.,vb[i,i])),
                             difference_mc_se_fb=se,pull=(delta[i]/se) if se else None))
    output.mkdir(parents=True,exist_ok=True)
    with (output/(stem+".csv")).open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    (output/(stem+".json")).write_text(json.dumps(tests,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prefix",type=Path,default=HERE/"fourlepton/archive-prefix200k.json")
    p.add_argument("--full",type=Path,default=HERE/"fourlepton/archive-spectra.json")
    p.add_argument("--split",type=Path,help="Compare two disjoint halves of the fixed-prefix candidate packet")
    p.add_argument("--output",type=Path,default=HERE/"fourlepton")
    args=p.parse_args()
    if args.split:
        write(halves(args.split),args.output,"prefix-halves")
    else:
        write(compare(args.prefix,args.full),args.output,"prefix-closure")
