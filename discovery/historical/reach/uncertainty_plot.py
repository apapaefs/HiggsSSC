"""Show the discovery probability after protecting against the fitted background uncertainties."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from auxiliary_power import effective_exposure
from inputs import HIST,HERE
from scan import ALPHA
from sideband_power import OnOff
from simultaneous import ConditionalJoint


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--scenario',default='simulated');p.add_argument('--joint',type=Path,default=HERE/'simultaneous-backgrounds.json')
    p.add_argument('--power-table',type=Path,default=HERE/'simulated-figures/sideband-discovery-power.csv')
    p.add_argument('--output',type=Path,default=HERE/'simulated-figures/uncertainty-power.pdf')
    a=p.parse_args();raw=json.loads(a.joint.read_text())
    if raw['scenario']!=a.scenario:raise ValueError('Inconsistent input model')
    ew=None
    interval=a.joint.parent/'ew-null-intervals.json'
    if a.scenario=='simulated_ew_weighted' and interval.exists():
        ew=json.loads(interval.read_text())
    with a.power_table.open() as stream:
        nominal=[r for r in csv.DictReader(stream) if r['channel']=='combined']
    rows=[dict(model='nominal_scan',luminosity_fb_inv=float(r['luminosity_fb_inv']),power=float(r['global_power']),
               mc_se=float(r['power_mc_se']),probability='calibrated scan') for r in nominal]
    es=effective_exposure(HIST/'fourlepton/hf.json')
    for tag,model in [('photon_transfer_HF',ConditionalJoint('combined',a.scenario,es)),
                      ('photon_transfer_HF_electron',ConditionalJoint('combined',a.scenario,es)),
                      ('photon_only',OnOff('diphoton',a.scenario))]:
        model.p0=raw['photon_null_transfer']['fraction_ceiling']
        model.wg=np.log((model.p1/(1-model.p1))/(model.p0/(1-model.p0)))
        model.gmax=raw['electron_stress']['conservative_sum_fb'] if tag.endswith('electron') else 0.
        if ew and tag!='photon_only':
            i=model.model.anchor;lo=ew['lepton_prompt_minimum_fb'][i];hi=ew['lepton_prompt_maximum_fb'][i]
            model.s4+=model.b4-lo;model.b4=lo;model.gmax+=hi-lo
        level=ALPHA/len(model.model.mass)
        for x in np.arange(1.,14.01,.5):
            rows.append(dict(model=tag,luminosity_fb_inv=x,power=model.power(x,level),
                             mc_se='',probability='sufficient power at true 125 GeV'))
    with a.output.with_suffix('.csv').open('w',newline='') as stream:
        w=csv.DictWriter(stream,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    fig,ax=plt.subplots(figsize=(6.7,4.),layout='constrained')
    styles=[('nominal_scan','Combined, nominal scan','#272a2c','-'),
            ('photon_transfer_HF',('Combined, photon transfer, EW and heavy flavour' if ew else 'Combined, photon transfer and heavy flavour'),'#177e82','-'),
            ('photon_transfer_HF_electron','Also allowing instrumental electrons','#995c28','-'),
            ('photon_only','Diphotons alone, photon transfer envelope','#5871a1','--')]
    for tag,label,color,line in styles:
        points=[r for r in rows if r['model']==tag];x=[r['luminosity_fb_inv'] for r in points];y=[r['power'] for r in points]
        if tag=='nominal_scan':
            ax.errorbar(x,y,yerr=[r['mc_se'] for r in points],color=color,fmt='o-',ms=3.3,label=label,lw=1.6)
        else:ax.plot(x,y,color=color,ls=line,label=label,lw=1.8)
    for v in (.5,.9):ax.axhline(v,color='.72',lw=.8,ls=':',zorder=0)
    ax.set(ylim=(-.015,1.015),xlim=(0,14),xlabel=r'Integrated luminosity [fb$^{-1}$]',ylabel='Discovery probability')
    ax.legend(frameon=False,loc='lower right',fontsize=8)
    ax.tick_params(direction='in',top=True,right=True)
    fig.savefig(a.output,metadata={'CreationDate':None,'ModDate':None});plt.close(fig)


if __name__=='__main__':main()
