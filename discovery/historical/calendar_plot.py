"""Draw the two proposed SSC startup histories and the fixed-exposure discovery opportunities."""
import argparse
import csv
from datetime import date, timedelta
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np

HERE=Path(__file__).resolve().parent
SCHEDULES={
    "lhc_like":("LHC-like startup","cms_scaled_cumulative_fb_inv"),
    "ssc_plan":("Slower SSC startup","slower_ssc_cumulative_fb_inv"),
}


def plot(record, calendar, out):
    run=json.loads(record.read_text())
    if run["scenario"] not in ("simulated","simulated_prefix","simulated_full_qq","simulated_ew_weighted","simulated_direct_ew") or (run["channel"],run["treatment"])!=("combined","photon_on_off_scan"):
        raise ValueError("Expected the historical, combined mass scan with fitted photon normalization")
    with calendar.open() as f:
        days=list(csv.DictReader(f))
    dates=np.array([date.fromisoformat(day["ssc_date"]) for day in days])
    rows=[]
    fig,axes=plt.subplots(1,2,figsize=(8.8,3.8),sharex=True,layout="constrained")
    for ax,(key,(title,column)) in zip(axes,SCHEDULES.items()):
        cumulative=np.array([float(d[column]) for d in days])
        if np.any(np.diff(cumulative)<0):
            raise ValueError("Cumulative exposure decreases in "+key)
        ax.step(dates,cumulative,where="post",color="#293c49",label="Recorded exposure",lw=1.4)
        for c,color in zip(sorted(run["crossings"],key=lambda r:r["power_requested"]),("#087f86","#b25f30")):
            power=c["power_requested"]
            lumi=c["global_luminosity_fb_inv"]
            index=int(np.searchsorted(cumulative,lumi))
            found=c["calendar"][key]
            ax.axhline(lumi,color=color,ls="--",lw=.9,label=f"{power:.0%} power, {lumi:.2f} fb$^{{-1}}$")
            if index<len(dates):
                day=dates[index]
                ready=day+timedelta(days=16)
                seminar=next(d for year in (ready.year,ready.year+1)
                             for d in (date(year,7,4),date(year,12,13)) if d>=ready)
                if found!={"data":day.isoformat(),"seminar":seminar.isoformat()}:
                    raise ValueError("Calendar and search record disagree")
                ax.plot(day,lumi,marker="o",ms=4,color=color)
                ax.plot(seminar,lumi,marker="D",ms=4,color=color,markerfacecolor="white")
            else:
                if found is not None:
                    raise ValueError("Seminar outside the luminosity record")
                day=seminar=""
            rows.append(dict(schedule=key,discovery_probability=power,exposure_fb_inverse=lumi,
                             data_available=day,announcement_opportunity=seminar))
        ax.set(title=title,xlim=(dates[0],dates[-1]+timedelta(days=20)),ylim=(0,None),xlabel="Projected SSC date")
        ax.xaxis.set_major_locator(mdates.MonthLocator(bymonth=(1,7)))
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%b\n%Y"))
        ax.tick_params(direction="in",top=True,right=True,labelsize=8)
    axes[0].set_ylabel(r"Integrated luminosity [fb$^{-1}$]")
    axes[0].legend(loc="upper left",frameon=False,fontsize=8)
    for marker,label,fill in (("o","Exposure available","#293c49"),("D","Seminar opportunity","white")):
        axes[1].plot([],[],ls="none",marker=marker,color="#293c49",markerfacecolor=fill,ms=4,label=label)
    handles,labels=axes[1].get_legend_handles_labels()
    axes[1].legend(handles[-2:],labels[-2:],frameon=False,loc="upper left",fontsize=8)
    title=r"One SSC experiment, combined global $5\sigma$ search at $m_H=125$ GeV"
    if run["scenario"]=="simulated_prefix":
        title+="\n"+r"First 200,000 $q\bar q$ showers per flavour, three EW $4\ell jj$ modes omitted"
    if run["scenario"]=="simulated_full_qq":
        title+="\n"+r"Full $q\bar q$ samples, three EW $4\ell jj$ modes excluded"
    if run["scenario"]=="simulated_ew_weighted":
        title+="\n"+r"Full $q\bar q$ samples and eight rare prompt processes, including EW $4\ell jj$"
    if run["scenario"]=="simulated_direct_ew":
        title+="\n"+r"Directly generated electroweak $4\ell jj$ background"
    fig.suptitle(title,fontsize=12)
    out.mkdir(parents=True,exist_ok=True)
    fig.savefig(out/"historical-calendar.pdf",metadata={"CreationDate":None,"ModDate":None})
    plt.close(fig)
    with (out/"historical-calendar.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def repeated(record,out):
    run=json.loads(record.read_text())
    rows=[]
    fig,axes=plt.subplots(1,2,figsize=(8.8,3.65),sharex=True,sharey=True,layout="constrained")
    for ax,(schedule,(title,_)) in zip(axes,SCHEDULES.items()):
        variants=[r for r in run["results"] if r["schedule"]==schedule]
        if len(variants)!=2:
            raise ValueError("Expected two instrumental-background hypotheses per startup schedule")
        for v,color in zip(variants,("#087f86","#ab643b")):
            looks=v["opportunities"]
            if len(looks)!=8:
                raise ValueError("Expected eight scheduled seminar dates")
            days=[date.fromisoformat(x["seminar"]) for x in looks]
            power=np.array([x["probability_discovery_by_seminar"] for x in looks])
            error=np.array([x["mc_se"] for x in looks])
            if np.any(np.diff(power)<0) or any(x["design_extension"]!=(d.year==2006) for x,d in zip(looks,days)):
                raise ValueError("Invalid cumulative discovery history")
            label="Zero instrumental rate" if v["instrumental"]=="zero" else "GEM electron transfer and correlated jets"
            ax.step(days,power,where="post",color=color,lw=1.35,label=label)
            ax.errorbar(days,power,yerr=error,fmt="o",ms=3.1,color=color,capsize=2)
            rows.extend(dict(schedule=schedule,instrumental=v["instrumental"],**x) for x in looks)
        for target in (.5,.9):
            ax.axhline(target,color=".65",ls=":",lw=.75)
        ax.axvspan(date(2006,1,1),date(2006,12,31),color="#66737e",alpha=.11,zorder=0)
        ax.set(title=title,xlabel="Scheduled seminar",xlim=(date(2003,6,1),date(2006,12,31)),ylim=(-.035,1.04))
        ax.xaxis.set_major_locator(mdates.MonthLocator(bymonth=(7,)))
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%b\n%Y"))
        ax.tick_params(direction="in",top=True,right=True)
    axes[0].set_ylabel("Lower bound on discovery probability")
    axes[0].legend(frameon=False,fontsize=7,loc="upper left")
    axes[1].text(.97,.06,"2006 extrapolation",transform=axes[1].transAxes,ha="right",fontsize=7,color="#505860")
    fig.suptitle(r"Combined $5\sigma$ search at eight scheduled seminars, $m_H=125$ GeV",fontsize=12)
    out.mkdir(parents=True,exist_ok=True)
    fig.savefig(out/"scheduled-announcements.pdf",metadata={"CreationDate":None,"ModDate":None})
    plt.close(fig)
    with (out/"scheduled-announcements.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--record",type=Path,default=HERE/"reach/simulated-combined-sideband-scan.json")
    p.add_argument("--calendar",type=Path,default=HERE/"reach/ssc-mock-luminosity.csv")
    p.add_argument("--output",type=Path,default=HERE)
    p.add_argument("--looks",type=Path,help="Draw the jointly calibrated history of repeated seminar tests")
    args=p.parse_args()
    if args.looks:
        repeated(args.looks,args.output)
    else:
        plot(args.record,args.calendar,args.output)
