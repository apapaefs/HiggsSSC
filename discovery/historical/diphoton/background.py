"""Assemble the cut-based SSC photon spectrum and its independent MC components."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

HERE=Path(__file__).resolve().parent
CORE=("bkg_prompt_aa","bkg_gamma_j","bkg_loop_gg_aa","bkg_dijet_double_fake","bkg_dy_ee")
RARE=("w_gamma","z_gamma","w_gammagamma","z_gammagamma","tt_gammagamma")
EDGES=np.arange(70.,171.)


def assemble(base, variant="nominal", half="all"):
    prefix={"nominal":"gem_matched","all_quark":"gem_all_quark","all_gluon":"gem_all_gluon",
            "positive_correlation":"gem_twice_matched","gem_fake_stress":"gem_matched",
            "born_mixture":"gem_all_quark","mass_dependent_isolation":"gem_matched","fixed_cone_prompt":"gem_matched","jet_veto":"gem_matched"}[variant]
    transfer=json.loads((base/"isolation-transfer.json").read_text())
    rates={}
    covs={}
    correlated={}
    shared={}
    with np.load(base/"continuum.npz",allow_pickle=False) as f:
        for proc in CORE:
            if proc=="bkg_dijet_double_fake": continue
            key=proc+"_"+(half if proc in CORE[:2] else "all")
            r=f[key+"_rate"].copy()
            c=f[key+"_cov"].copy()
            if proc=="bkg_loop_gg_aa":
                with np.load(base/"box.npz",allow_pickle=False) as box:
                    np.testing.assert_array_equal(box["edges"],EDGES)
                    r=box["rate"].copy()
                    c=box["cov"].copy()
            # Transfer the measured angular-selected real-photon efficiency.
            # The gg box has two real photons; use the direct-pair result as a proxy.
            # DY carries its archived electron-fake response.
            src="bkg_prompt_aa" if proc=="bkg_loop_gg_aa" else proc
            factor=1.
            if src in transfer and variant!="jet_veto":
                t=transfer[src]["estimates"][0]
                factor=t["ratio"]
                if not 0<factor<3: raise ValueError(f"Invalid isolation transfer for {proc}")
                if variant=="mass_dependent_isolation":
                    slices=transfer[src]["estimates"][1:4]
                    centers=[np.mean(s["range_gev"]) for s in slices]
                    weights=[np.interp((EDGES[1:]+EDGES[:-1])/2,centers,basis) for basis in np.eye(len(slices))]
                    factor=sum(w*s["ratio"] for w,s in zip(weights,slices))
                    for i,(w,s) in enumerate(zip(weights,slices)):
                        key=(src,i)
                        correlated[key]=correlated.get(key,0.)+r*w*s["paired_mc_se"]
                elif variant=="fixed_cone_prompt" and src=="bkg_prompt_aa":
                    fixed=json.loads((base/"diphox/comparison.json").read_text())["ssc_120_130"]
                    factor*=fixed["projected_to_shower_ratio"]
                    # The nominal isolation ratio cancels when we normalize to DIPHOX.
                    rel_err=fixed["transfer_mc_se"]/fixed["approximate_fixed_cone_to_detector"]
                    correlated[src]=correlated.get(src,0.)+r*factor*rel_err
                else:
                    stress=2. if proc=="bkg_gamma_j" and variant=="gem_fake_stress" else 1.
                    factor*=stress
                    correlated[src]=correlated.get(src,0.)+r*stress*t["paired_mc_se"]
            rates[proc]=r*factor
            covs[proc]=c*(np.outer(factor,factor) if np.ndim(factor) else factor**2)
            if proc not in CORE[:2]: shared[proc]=covs[proc]
    with np.load(base/"dijet.npz",allow_pickle=False) as f:
        j=f["variants"].tolist().index(prefix)
        factor=4. if variant=="gem_fake_stress" else 1.
        rates[CORE[3]]=f[half+"_rate"][j]*factor
        covs[CORE[3]]=f[half+"_cov"][j]*factor**2
        if variant=="born_mixture":
            # Transfer measured Born flavours in ten-GeV bins to the shower spectrum.
            bins=json.loads((base/"flavour-transfer.json").read_text())["ranges"][2:]
            ratio=np.repeat([b["mixed_over_quark"] for b in bins],10)
            rates[CORE[3]]*=ratio
            covs[CORE[3]]*=np.outer(ratio,ratio)
    rare=np.genfromtxt(base/"rare-spectra.csv",delimiter=",",names=True)
    with np.load(base/"rare-covariance.npz",allow_pickle=False) as f:
        for proc in RARE:
            rates[proc]=rare[proc]
            covs[proc]=f[proc].sum(axis=0)
            shared[proc]=covs[proc]
    return rates,covs,shared,correlated


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,default=HERE)
    p.add_argument("--output",type=Path,default=HERE)
    a=p.parse_args()
    a.output.mkdir(parents=True,exist_ok=True)
    moments={}
    results={}
    for variant in ("nominal","jet_veto","all_quark","all_gluon","positive_correlation","born_mixture","mass_dependent_isolation","fixed_cone_prompt","gem_fake_stress"):
        rates,cov,_,corr=assemble(a.input,variant)
        total=sum(rates.values())
        moments[variant+"_rate"]=total
        moments[variant+"_cov"]=sum(cov.values())
        idx=(EDGES[:-1]>=120)&(EDGES[1:]<=130)
        if variant=="fixed_cone_prompt":
            # The replacement fixes the integrated prompt rate in the reference
            # window. Propagate shower statistics through its normalized shape.
            prompt=rates["bkg_prompt_aa"]+rates["bkg_loop_gg_aa"]
            before=cov["bkg_prompt_aa"]+cov["bkg_loop_gg_aa"]
            jac=np.eye(len(prompt))-np.outer(prompt/prompt[idx].sum(),idx)
            moments[variant+"_cov"]+=jac@before@jac.T-before
        moments[variant+"_transfer_cov"]=sum([np.outer(v,v) for v in corr.values()],start=np.zeros((100,100)))
        results[variant]={k:dict(rate_fb=float(r[idx].sum()),mc_se_fb=float(np.sqrt(cov[k][np.ix_(idx,idx)].sum()))) for k,r in rates.items()}
        if variant=="nominal":
            with (a.output/"background-spectra.csv").open("w",newline="") as h:
                w=csv.writer(h);w.writerow(["low_gev","high_gev",*CORE,*RARE,"total_fb"])
                for i,lo in enumerate(EDGES[:-1]):w.writerow([lo,lo+1,*[rates[k][i] for k in CORE+RARE],total[i]])
    np.savez_compressed(a.output/"background-variations.npz",edges=EDGES,**moments)
    (a.output/"background-window.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")

if __name__=="__main__":
    main()
