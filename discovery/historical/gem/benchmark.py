"""Compare fresh historical signal and direct continuum events with the GEM tables."""
import argparse
import csv
import gzip
import json
from pathlib import Path

import numpy as np

HERE=Path(__file__).resolve().parent
ANCHORS=HERE.parents[1]/"data/gem-table18.csv"


def read_csv(path):
    with path.open() as stream:
        return [{k: float(v) for k,v in row.items()} for row in csv.DictReader(stream)]


def write_csv(path, rows):
    with path.open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=rows[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def estimate(values):
    values=np.asarray(values)
    return values.mean(axis=0),values.std(axis=0,ddof=1)/np.sqrt(len(values))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=HERE)
    parser.add_argument("--signal",type=Path,default=HERE/"signal-runs.json.gz")
    parser.add_argument("--direct",type=Path,default=HERE/"direct-runs.json.gz")
    args=parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    signal=json.loads(gzip.decompress(args.signal.read_bytes()))
    direct=json.loads(gzip.decompress(args.direct.read_bytes()))
    literature=read_csv(HERE/"reference.csv")
    source={r["mass_gev"]:r for r in literature}
    masses=sorted(source)
    fine=np.array(signal["mass_offset_edges_gev"])
    edges=np.array(direct["mass_edges_gev"])
    direct_runs=[r for r in direct["runs"] if r["generator_ptmin_gev"]==12]
    low_runs=[r for r in direct["runs"] if r["generator_ptmin_gev"]==8]
    bins=np.array([r["bins_fb"]["nll_angular"] for r in direct_runs])
    checks, table_counts, spectra, cutflow, matched_reach=[],[],[],[],[]
    for a in read_csv(ANCHORS):
        m=a["mass_gev"]
        s=[r for r in signal["runs"] if r["mass_gev"]==m]
        ref=source[m]
        for stage in s[0]["rates_fb"]:
            value,se=estimate([r["rates_fb"][stage] for r in s])
            cutflow.append(dict(mass_gev=int(m),stage=stage,rate_fb=value,mc_se_fb=se,
                                reference_fb=ref.get(stage+"_signal_fb","")))
        def compare(observable,units,target,draws,method):
            v,se=estimate(draws)
            checks.append(dict(mass_gev=int(m),observable=observable,unit=units,reference=target,
                               calculated=v,mc_se=se,ratio=v/target,method=method))
        for stage in ("lo","inclusive","identified","angular"):
            compare(f"signal_{stage}","fb",ref[stage+"_signal_fb"],[r["rates_fb"][stage] for r in s],
                    "native signal MC")
        compare("angular_signal_no_extra_cone_noise","fb",ref["angular_signal_fb"],
                [r["rates_fb"]["angular_without_cone_noise"] for r in s],"detector variation")
        for key in ("core_width_gev","pointing_width_gev"):
            compare(key,"GeV",a["resolution_gev"],[r[key] for r in s],
                    "MC central 68.27 percent half-width")
        band=(edges[:-1]>=m-3)&(edges[1:]<=m+3)
        for label in ("isolated","identified","angular"):
            for cut,records in [(12,direct_runs),(8,low_runs)]:
                compare(f"direct_{label}_pTmin{cut}","fb/GeV",ref[f"direct_{label}_fb_per_gev"],
                        [np.mean(np.array(r["bins_fb"][f"nll_{label}"])[band]) for r in records],
                        "native Born and box MC times GEM Fig. 12 ratio")
        photon_jet=ref["photon_quark_fb_per_gev"]+ref["photon_gluon_fb_per_gev"]
        jj=ref["dijet_fb_per_gev"]
        density=a["background_fb_per_gev"]
        resolution=a["resolution_gev"]
        sig=.955*a["accepted_signal_fb"]
        for scenario,rho in (("nominal",density),("jet_fake_variation",density+photon_jet+3*jj)):
            window=4*resolution*rho
            z=sig*np.sqrt(10/window)
            table_counts.append(dict(mass_gev=int(m),scenario=scenario,signal_window_fb=sig,
                                     bkg_fb_per_gev=rho,bkg_window_fb=window,z_at_10_fb_inv=z,
                                     gem_reference_z=a["diphoton_significance"] if scenario=="nominal" else None,
                                     known_mass_L5_fb_inv=25*window/sig**2))
        compare("total_background_density","fb/GeV",density,bins[:,band].mean(axis=1)+photon_jet+jj,
                "native corrected direct MC plus GEM Table 14 jet fakes")
        rate_mc,s_err=estimate([r["rates_fb"]["window"] for r in s])
        rho_mc,b_err=estimate(bins[:,band].mean(axis=1)+photon_jet+jj)
        for name,rate,rho,ds,db in (("GEM tables",sig,density,0.,0.),
                                     ("MC signal",rate_mc,density,s_err,0.),
                                     ("MC direct background",sig,rho_mc,0.,b_err),
                                     ("MC signal and direct background",rate_mc,rho_mc,s_err,b_err)):
            l5=25*4*resolution*rho/rate**2
            matched_reach.append(dict(mass_gev=int(m),scenario=name,signal_window_fb=rate,
                                      background_window_fb=4*resolution*rho,
                                      known_mass_L5_fb_inv=l5,mc_se_fb_inv=l5*np.hypot(2*ds/rate,db/rho)))
        for low in np.arange(m-10,m+10):
            high=low+1
            i=int(np.flatnonzero(edges[:-1]==low)[0])
            j=(fine[:-1]>=low-m)&(fine[1:]<=high-m)
            center=low+.5
            def interpolated(name):
                return np.interp(center,masses,[r[name] for r in literature])
            sigbin,sigerr=estimate([np.asarray(r["energy_hist"]["bins_fb"])[j].sum() for r in s])
            directbin,direrr=estimate(bins[:,i])
            photonjet=interpolated("photon_quark_fb_per_gev")+interpolated("photon_gluon_fb_per_gev")
            dijet=interpolated("dijet_fb_per_gev")
            spectra.append(dict(mass_gev=int(m),low_gev=low,high_gev=high,signal_fb=sigbin,
                                signal_mc_se_fb=sigerr,direct_fb=directbin,direct_mc_se_fb=direrr,
                                photon_jet_gem_fb=photonjet,dijet_gem_fb=dijet,
                                background_fb=directbin+photonjet+dijet))
    write_csv(args.output/"comparison.csv",checks)
    write_csv(args.output/"historical-counting.csv",table_counts)
    write_csv(args.output/"matched-reach.csv",matched_reach)
    write_csv(args.output/"cutflow.csv",cutflow)
    write_csv(args.output/"spectrum.csv",spectra)
    all_masses=sorted({r["mass_gev"] for r in signal["runs"]})
    shape=[]
    for m in all_masses:
        runs=[r for r in signal["runs"] if r["mass_gev"]==m]
        pre=[r["rates_fb"]["inclusive"] for r in runs]
        acc=[r["rates_fb"]["angular"]/x for r,x in zip(runs,pre)]
        a,da=estimate(acc)
        width,error=estimate([r["core_width_gev"] for r in runs])
        shape.append(dict(mass_gev=m,acceptance=a,acceptance_mc_se=da,
                          core_width_gev=width,core_width_mc_se_gev=error))
    write_csv(args.output/"mass-response.csv",shape)
    plot(spectra,args.output)


def plot(rows,output):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(2,2,figsize=(9,4.8),sharex="col",gridspec_kw={"height_ratios":[3,1]})
    fig.subplots_adjust(left=.09,right=.985,top=.93,bottom=.24,hspace=.06,wspace=.17)
    for i,m in enumerate((120,140)):
        ax,bx=axes[:,i]
        selected=[r for r in rows if r["mass_gev"]==m]
        centers=np.array([r["low_gev"]+.5 for r in selected])
        e=np.r_[centers-.5,centers[-1]+.5]
        def expected(k):
            return 10*np.array([r[k] for r in selected])
        total=np.zeros(len(centers))
        for k,label,c in (("dijet_gem_fb","Dijet (GEM)","#d5ae64"),
                          ("photon_jet_gem_fb","Photon + jet (GEM)","#85b4bb"),
                          ("direct_fb","Direct (reweighted MC)","#507d9f")):
            v=expected(k)
            ax.stairs(total+v,e,baseline=total,fill=True,color=c,label=label)
            total+=v
        ax.stairs(total+expected("signal_fb"),e,color="#992d37",label="Signal + background",lw=1.7)
        ax.errorbar(centers,total,yerr=expected("direct_mc_se_fb"),ls="none",lw=.7,color="0.25",
                    label="Direct MC error")
        ax.set(xlim=(e[0],e[-1]),ylim=(0,None))
        ax.set_title(fr"$m_H={m}$ GeV, 10 fb$^{{-1}}$",loc="left",fontsize=11)
        ax.tick_params(direction="in",top=True,right=True)
        bx.stairs(expected("signal_fb"),e,color="#992d37")
        bx.set(xlabel=r"$m_{\gamma\gamma}$ [GeV]",ylim=(0,None))
        bx.set_xticks(np.arange(e[0],e[-1]+1,5.))
        bx.tick_params(direction="in",top=True,right=True)
    axes[0,0].set_ylabel("Expected events / GeV")
    axes[1,0].set_ylabel("Signal / GeV")
    handles,labels=axes[0,0].get_legend_handles_labels()
    fig.legend(handles,labels,loc="lower center",ncol=3,frameon=False,fontsize=8)
    fig.savefig(output/"diphoton-mass.pdf",metadata={"CreationDate":None,"ModDate":None})
    plt.close(fig)


if __name__=="__main__":
    main()
