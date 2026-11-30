"""Jointly size-controlled power for eight predeclared discovery announcements in each startup scenario."""
import argparse
import csv
import datetime as dt
import json
from pathlib import Path

import numpy as np
from scipy.stats import binom

from auxiliary_power import effective_exposure
from inputs import HERE,HIST
from scan import ALPHA
from simultaneous import ConditionalJoint
from sideband_power import OnOff


def luminosities():
    with (HERE/'ssc-mock-luminosity.csv').open() as stream:source=list(csv.DictReader(stream))
    out={}
    for label,key in [('lhc_like','cms_scaled_cumulative_fb_inv'),('ssc_plan','slower_ssc_cumulative_fb_inv')]:
        archive={r['ssc_date']:float(r[key]) for r in source}
        last=dt.date.fromisoformat(source[-1]['ssc_date']).year
        final=[r for r in source if r['ssc_date'].startswith(str(last))]
        daily=np.array([float(r['cms_scaled_daily_fb_inv']) for r in final])
        total=archive[source[-1]['ssc_date']];daily=10*daily.cumsum()/daily.sum()
        final_dates={r['ssc_date'][5:]:x for r,x in zip(final,daily)}
        series=[]
        for year in range(2003,2007):
            for month,day in [(7,4),(12,13)]:
                event=dt.date(year,month,day);frozen=event-dt.timedelta(days=16)
                extrap=frozen.year>last
                lumi=(total+10*(frozen.year-last-1)+final_dates[frozen.isoformat()[5:]]
                      if extrap else archive[frozen.isoformat()])
                series.append(dict(seminar=event.isoformat(),data_cutoff=frozen.isoformat(),
                                   luminosity_fb_inv=lumi,design_extension=extrap))
        out[label]=series
    return out


def cumulative_power(model,series,toys,seed):
    """Count true-125 GeV crossings in the same growing data set for all examinations."""
    rng=np.random.default_rng(seed)
    hit=np.zeros(toys,dtype=bool)
    counts=np.zeros((3,toys),dtype=int);previous=0.
    results=[]
    family=len(model.model.mass)*len(series);alpha=ALPHA/family
    for entry in series:
        lumi=entry['luminosity_fb_inv'];delta=lumi-previous;previous=lumi
        means=np.r_[model.bb+model.sb,model.b4+model.s4]*delta
        counts+=rng.poisson(means[:,None],size=(3,toys))
        on,off,k=counts;total=on+off
        totals,indices=np.unique(total,return_inverse=True)
        if model.b4==0:
            new=on>binom.isf(alpha,totals,model.p0)[indices]
        else:
            pn,_,score,size=model.lepton_laws(lumi,alpha)
            # Restrict the numerical grid to N realized by injected experiments.
            # Every conditional N has its own independently size-controlled boundary.
            new=np.zeros(toys,dtype=bool)
            for start in range(0,len(totals),128):
                n=totals[start:start+128]
                use=(indices>=start)&(indices<start+len(n))&(k<len(score))
                cut=model.critical(n,alpha,pn,score,size)
                new[use]=on[use]>=cut[indices[use]-start,k[use]]
        first=new&~hit;hit|=new
        prob=float(hit.mean())
        results.append(dict(**entry,first_crossing=int(first.sum()),single_look_power=float(new.mean()),
                            probability_discovery_by_seminar=prob,mc_se=np.sqrt(prob*(1-prob)/toys)))
    return results


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--scenario',default='simulated');p.add_argument('--joint',type=Path,default=HERE/'simultaneous-backgrounds.json')
    p.add_argument('--ew-interval',type=Path,help='Envelope of alternative EW prompt rates at all tested masses')
    p.add_argument('--output',type=Path,default=HERE/'scheduled-looks.json')
    p.add_argument('--toys',type=int,default=90000);p.add_argument('--seed',type=int,default=20261130)
    a=p.parse_args();joint=json.loads(a.joint.read_text())
    if joint['scenario']!=a.scenario:raise ValueError('Inconsistent input scenarios')
    model=ConditionalJoint('combined',a.scenario,effective_exposure(HIST/'fourlepton/hf.json'))
    model.p0=joint['photon_null_transfer']['fraction_ceiling']
    model.wg=np.log((model.p1/(1-model.p1))/(model.p0/(1-model.p0)))
    extra=0.
    if a.ew_interval:
        bounds=json.loads(a.ew_interval.read_text());i=model.model.anchor
        if bounds['masses_gev']!=model.model.mass.tolist():raise ValueError('Inconsistent EW discovery mass grid')
        low=bounds['lepton_prompt_minimum_fb'][i];high=bounds['lepton_prompt_maximum_fb'][i]
        if not low<=model.b4<=high:raise ValueError('EW interval excludes the nominal lepton background')
        model.s4+=model.b4-low;model.b4=low;extra=high-low
    result=[]
    for stress in joint['results']:
        model.gmax=stress['instrumental_upper_fb']+extra
        for history,series in luminosities().items():
            rows=cumulative_power(model,series,a.toys,a.seed)
            result.append(dict(instrumental=stress['instrumental'],schedule=history,opportunities=rows))
    photon=OnOff('diphoton',a.scenario);photon.p0=model.p0
    photon_only=[dict(schedule=history,opportunities=cumulative_power(photon,series,a.toys,a.seed))
                 for history,series in luminosities().items()]
    a.output.write_text(json.dumps(dict(ew_prompt_treatment=('mass-dependent EW envelope' if a.ew_interval else 'nominal prompt rates'),
        ew_extra_interval_at_125_fb=extra,photon_only=photon_only,scenario=a.scenario,toys=a.toys,seed=a.seed,results=result,
        family='161 tested masses and exactly eight seminar dates 2003–2006, with equal alpha allocation across all 1,288 opportunities. Every look uses its cumulative collision data, the same observed zero heavy-flavour controls and data frozen 16 days before the seminar.',
        scope='Global false-positive probability bounded across all announced masses and looks in a single startup history. The probabilities of reaching the true 125 GeV rejection region are conservative lower bounds on discovery by each date. Each schedule is a distinct counterfactual. The instrumental null permits the listed envelope; injected signal and prompt collision background are nominal and heavy-flavour and instrumental truth are zero.'),indent=2)+'\n')


if __name__=='__main__':main()
