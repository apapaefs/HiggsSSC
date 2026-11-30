"""Propagate variation of the simulated photon-continuum on/off transfer into power."""
import argparse
import json
from pathlib import Path

import numpy as np

from scan import ALPHA,HERE,HIST
from sideband_power import OnOff


VARIANTS=('nominal','born_mixture','all_gluon','positive_correlation','jet_veto','gem_fake_stress','all_quark','fixed_cone_prompt','mass_dependent_isolation')


def transfers(model):
    gamma=model.model.comp[0]
    out=[]
    with np.load(HIST/'diphoton/background-variations.npz') as f:
        edges=f['edges'];small=gamma['edges']
        left=np.maximum(small[:-1,None],edges[None,:-1]);right=np.minimum(small[1:,None],edges[None,1:])
        fraction=np.maximum(0,right-left)/np.diff(edges)
        on=fraction[model.on].sum(axis=0);side=fraction[model.side].sum(axis=0)
        for name in VARIANTS:
            rate=f[name+'_rate']
            if np.any(rate[(on+side)>0]<0):raise ValueError('Negative source mean in the transfer window')
            total=(on+side)@rate
            prob=on@rate/total
            gradient=(on-prob*(on+side))/total
            cov=f[name+'_cov'];transfer=f[name+'_transfer_cov']
            statistical=float(np.sqrt(max(0,gradient@cov@gradient)))
            response=float(np.sqrt(max(0,gradient@transfer@gradient)))
            out.append(dict(variant=name,on_fb=on@rate,side_fb=side@rate,p_on=prob,
                            mc_se=statistical,transfer_se=response,
                            plus_one_se=prob+statistical+response))
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--channel',choices=('diphoton','combined'),required=True);p.add_argument('--output',type=Path)
    p.add_argument('--scenario',default='simulated')
    a=p.parse_args();m=OnOff(a.channel,a.scenario);rows=transfers(m)
    if not np.isclose(m.p0,rows[0]['p_on']):raise ValueError('Cumulative mass spectra disagree')
    result=dict(variants=rows,true_p_on_nominal=m.p1,channel=a.channel,scenario=a.scenario,
        scope='Upper absolute on/total ratio across discrete variants; optional one MC plus transfer standard error. Conditional on the envelope and the injected nominal alternative.',envelopes=[])
    closure=json.loads((HIST/'diphoton/sidebands.json').read_text())['at_125']
    for row in rows:
        limits=[r['absolute_plus_se'] for r in closure if r['scenario']==row['variant']]
        if not limits: limits=[r['absolute_plus_se'] for r in closure if r['scenario']=='nominal']
        amplitude=max(limits)
        adjusted=(row['on_fb']+amplitude*m.sb[0])/(row['on_fb']+row['side_fb']+amplitude*sum(m.sb))
        row['closure_amplitude']=amplitude
        row['shape_closure']=max(adjusted,row['plus_one_se'])
    for field in ('p_on','plus_one_se','shape_closure'):
        highest=max(rows,key=lambda q:q[field]);ceiling=highest[field]
        m.p0=ceiling
        values=[]
        if m.p1>ceiling:
            m.wg=np.log((m.p1/(1-m.p1))/(ceiling/(1-ceiling)))
            for n in (1,len(m.model.mass)):
                for target in (.5,.9):
                    row=m.exposure(target,ALPHA/n);row['mass_hypotheses']=n;values.append(row)
        elif a.channel=='combined':
            # At the injected alternative the photon fraction is permitted by
            # this null envelope. Use the four-lepton count alone at 125 GeV.
            from likelihood import fourlepton_counting_reach
            for n in (1,len(m.model.mass)):
                for target in (.5,.9):
                    l,_=fourlepton_counting_reach(m.s4,m.b4,target,ALPHA/n)
                    values.append(dict(target_power=target,mass_hypotheses=n,luminosity_fb_inv=l,design_months=1.2*l))
        result['envelopes'].append(dict(field=field,limiting_variant=highest['variant'],p0_ceiling=ceiling,
            photon_signal_identifiable=bool(m.p1>ceiling),tests=values))
    if a.channel=='combined':
        from auxiliary_power import Auxiliary,effective_exposure
        es=effective_exposure(HIST/'fourlepton/hf.json')
        robust=Auxiliary('combined',a.scenario,es)
        four=Auxiliary('fourlepton',a.scenario,es)
        for envelope in result['envelopes']:
            robust.p0=envelope['p0_ceiling']
            photon=envelope['photon_signal_identifiable']
            if photon:
                robust.wg=np.log((robust.p1/(1-robust.p1))/(robust.p0/(1-robust.p0)))
            chosen=robust if photon else four
            protected=[]
            for n in (1,len(robust.model.mass)):
                for target in (.5,.9):
                    row=chosen.exposure(target,ALPHA/n)
                    protected.append(dict(mass_hypotheses=n,**row))
            envelope['with_empty_heavy_flavour_controls']=protected
    path=a.output or HERE/(a.scenario+'-'+a.channel+'-shape-envelope.json')
    path.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':main()
