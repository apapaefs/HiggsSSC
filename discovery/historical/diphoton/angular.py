"""Build the selected 80–160 GeV diphoton Collins–Soper distribution and verify its integral."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from plots import COLOURS, MODES, PDF_META, PHOTONS, plt, rows_to_csv, stacked
from background import CORE, RARE, assemble
from rare_summary import project as project_rare
from signal_rates import FLAVOURS, STAGES, fractions, measurements

EDGES=np.linspace(0.,.7,8)
NBINS=len(EDGES)-1


def signal(events,mode_rates):
    with np.load(events,allow_pickle=False) as f:
        receipts=json.loads(str(f["metadata"]))
        values=f["values"]
        columns=f["columns"].tolist()
    groups={}
    start=0
    for p in receipts:
        groups.setdefault(p["parent"],[]).append((p,values[start:start+p["saved"]]))
        start+=p["saved"]
    if start!=len(values):
        raise ValueError("Signal source counts disagree")
    result={}
    for mode in MODES:
        parts=[]
        for flavour in sorted(FLAVOURS):
            chunks=groups.pop("signal_"+mode+"_"+flavour)
            x=dict(zip(columns,np.concatenate([d for _,d in chunks]).T))
            w=np.concatenate([d[:,columns.index("weight")]*p["weight_scale"] for p,d in chunks])
            denom=sum(p["signed_attempted"]*p["weight_scale"] for p,d in chunks)
            w2=sum(p["w2"]*p["weight_scale"]**2 for p,d in chunks)
            n=sum(p["n"] for p,d in chunks)
            prob=measurements(x)[:,STAGES.index("trigger")]
            bins=np.searchsorted(EDGES,x["abscos"],side="right")-1
            keep=(x["mass"]>=80)&(x["mass"]<160)&(bins>=0)&(bins<NBINS)
            hist=np.zeros((len(w),NBINS))
            hist[np.flatnonzero(keep),bins[keep]]=prob[keep]
            rate,cov=fractions(hist,w,denom,w2)
            parts.append((n,rate,cov))
        info=mode_rates[mode]
        total=sum(n for n,_,_ in parts)
        scale=1000*info["production_pb"]*info["branching_fraction"]
        result[mode]=(sum(n/total*r for n,r,c in parts)*scale,
                      sum((n/total)**2*c for n,r,c in parts)*scale**2)
    if groups:
        raise ValueError("Unrecognized stable-Higgs parent")
    return result


def run(sources,base,packets,output,lumi):
    mode_rates=json.loads((base/"mode-rates.json").read_text())
    signal_rates=signal(sources/"signal-events.npz",mode_rates)
    transfer=json.loads((base/"isolation-transfer.json").read_text())
    rates={}
    cov={}
    shared={}
    samples={}
    for kind,names in (("nlo",(CORE[0],CORE[1],CORE[4])),("dijet",(CORE[3],)),("box",(CORE[2],))):
        reference={"nlo":"continuum.npz","dijet":"dijet.npz","box":"box.npz"}[kind]
        with np.load(sources/("angular-"+kind+".npz"),allow_pickle=False) as f, np.load(base/reference,allow_pickle=False) as mass:
            np.testing.assert_array_equal(f["edges"],EDGES)
            for proc in names:
                keys=("focused_inside","broad_outside") if kind=="box" else (proc,)
                for k in keys:
                    key=proc+"_all" if kind=="nlo" else ("all" if kind=="dijet" else k)
                    if int(f[k+"_events"])!=int(mass[key+"_events"]):
                        raise ValueError("Angular and mass projections use different source counts for "+k)
                    if key+"_ids" in mass:
                        np.testing.assert_array_equal(np.sort(f[k+"_ids"]),np.sort(mass[key+"_ids"]))
                raw=sum(f[k+"_rate"] for k in keys)
                rawcov=sum(f[k+"_cov"] for k in keys)
                source=CORE[0] if kind=="box" else proc
                ratio=1.
                if source in transfer:
                    scale=transfer[source]["estimates"][0]
                    ratio=scale["ratio"]
                    shared[source]=shared.get(source,0.)+raw*scale["paired_mc_se"]
                rates[proc]=raw*ratio
                cov[proc]=rawcov*ratio**2
                samples[proc]={k:int(f[k+"_events"]) for k in keys}
    for proc in RARE:
        rate,stat,norm,info=project_rare(packets,proc,EDGES)
        rates[proc]=rate
        cov[proc]=stat+norm
        samples[proc]={"generated":info["generated"]}
    bg=np.genfromtxt(base/"background-spectra.csv",names=True,delimiter=",")
    sig=np.genfromtxt(base/"signal-spectra.csv",names=True,delimiter=",",dtype=None,encoding="utf-8")
    sig=sig[sig["selection"]=="gem_approximation"]
    keep=(bg["low_gev"]>=80)&(bg["high_gev"]<=160)
    np.testing.assert_array_equal(bg["low_gev"],sig["low_gev"])
    _,mass_cov,_,_=assemble(base)
    validation={}
    for name in PHOTONS:
        total=float(bg[name][keep].sum())
        var=float(mass_cov[name][np.ix_(keep,keep)].sum())
        np.testing.assert_allclose([rates[name].sum(),cov[name].sum()],[total,var],rtol=3e-7,atol=1e-8,err_msg=name)
        validation[name]=dict(angular_integral_fb=float(rates[name].sum()),mass_integral_fb=total,
                              integral_mc_se_fb=float(np.sqrt(var)),source_events=samples[name])
    with np.load(base/"signal-covariance.npz",allow_pickle=False) as scov:
        mass_cells=len(STAGES)+np.flatnonzero(keep)
        for name,(rate,mc) in signal_rates.items():
            total=float(sig[name][keep].sum())
            var=float(scov[name][np.ix_(mass_cells,mass_cells)].sum())
            np.testing.assert_allclose([rate.sum(),mc.sum()],[total,var],rtol=3e-7,atol=1e-8,err_msg=name)
            validation[name]=dict(angular_integral_fb=float(rate.sum()),mass_integral_fb=total,
                                  integral_mc_se_fb=float(np.sqrt(var)),source_events=mode_rates[name]["generated"])
    signal_sum=sum(r for r,c in signal_rates.values())
    cov_signal=sum(c for r,c in signal_rates.values())
    bg_sum=sum(rates.values())
    cov_background=sum(cov.values())
    cov_transfer=sum(np.outer(v,v) for v in shared.values())
    rows=[]
    for i,(lo,hi) in enumerate(zip(EDGES[:-1],EDGES[1:])):
        rows.append(dict(low=lo,high=hi,**{n:rates[n][i] for n in PHOTONS},**{n:r[i] for n,(r,c) in signal_rates.items()},
                         signal_fb=signal_sum[i],background_fb=bg_sum[i],
                         signal_mc_se_fb=np.sqrt(cov_signal[i,i]),background_mc_se_fb=np.sqrt(cov_background[i,i]),
                         common_isolation_mc_se_fb=np.sqrt(cov_transfer[i,i])))
    output.mkdir(parents=True,exist_ok=True)
    rows_to_csv(output/"angular-selected.csv",rows)
    (output/"angular-validation.json").write_text(json.dumps(validation,indent=2)+"\n")
    np.savez_compressed(output/"angular-covariance.npz",edges=EDGES,**cov,
                        **{name:c for name,(r,c) in signal_rates.items()},common_isolation_cov=cov_transfer)
    figure,(ax,ratio)=plt.subplots(2,1,sharex=True,figsize=(7.4,5.8),layout="constrained",
                                  gridspec_kw={"height_ratios":[3.4,1.15]})
    uncertainty=lumi*np.sqrt(np.diag(cov_background))
    stacked(ax,EDGES,[lumi*rates[name] for name in PHOTONS],list(PHOTONS.values()),COLOURS,lumi*signal_sum,uncertainty)
    ax.set(ylabel="Expected events / 0.1",ylim=(0,1.38*lumi*max(bg_sum+signal_sum)),
           title=rf"SSC expectation, $\sqrt{{s}}=40$ TeV, {lumi:g} fb$^{{-1}}$, $80\leq m_{{\gamma\gamma}}<160$ GeV")
    ax.legend(frameon=False,ncols=3,fontsize=8,loc="upper left")
    excess=signal_sum/bg_sum
    ratio.stairs(1+excess,EDGES,baseline=None,color="#931c2e",lw=1.5)
    ratio.axhline(1,color=".45",ls=":",lw=.9)
    ratio.set(xlim=(0,.7),ylim=(1-.07*max(excess),1+1.13*max(excess)),
              xlabel=r"$|\cos\theta^*_{\rm CS}|$",ylabel=r"$(S+B)/B$")
    ratio.ticklabel_format(axis="y",style="plain",useOffset=False)
    ratio.tick_params(direction="in",top=True,right=True)
    figure.savefig(output/"angular-selected.pdf",metadata=PDF_META)
    plt.close(figure)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sources",type=Path,default=HERE)
    p.add_argument("--input",type=Path,default=HERE)
    p.add_argument("--rare-packets",type=Path,required=True)
    p.add_argument("--output",type=Path,default=HERE)
    p.add_argument("--luminosity",type=float,default=10.)
    args=p.parse_args()
    run(args.sources,args.input,args.rare_packets,args.output,args.luminosity)
