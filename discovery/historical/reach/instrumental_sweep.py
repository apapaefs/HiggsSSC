"""Determine when uncalibrated detector backgrounds could account for the four-lepton excess."""
import argparse
import json
from pathlib import Path

import numpy as np

from auxiliary_power import effective_exposure
from inputs import HIST,HERE
from scan import ALPHA
from sideband_power import OnOff
from simultaneous import optimized


def opportunity_coefficients(search,remaining):
    with np.load(HIST/'fourlepton_controls/fake-candidates.npz') as f:
        events=f['events'];samples=f['processes']
    flavours=('4e','4mu','2e2mu');select=np.zeros(len(events),bool)
    j=search.anchor
    windows={}
    for i,flavour in enumerate(flavours):
        c=next(c for c in search.comp if c['name']==flavour)
        low,high=c['edges'][[c['lo'][j],c['hi'][j]]]
        windows[flavour]=[low,high]
        select|=(events['flavour']==i)&(events['mass_gev']>=low)&(events['mass_gev']<high)
    selected=events[select];results=[]
    for i,sample in enumerate(samples):
        for frac in (.5,1.):
            group=selected[(selected['sample']==i)&(selected['visible_fraction']==frac)]
            for key in sorted(set(group['region'])):
                rows=group[group['region']==key]
                _,index=np.unique(rows['source'],return_inverse=True)
                weights=np.bincount(index,weights=rows['coefficient_fb'])
                c=weights.sum();se=np.linalg.norm(weights);joint=remaining/c
                result=dict(sample=str(sample),visible_fraction=frac,probe=str(key),source_events=len(weights),
                            assignments=len(rows),coefficient_fb=c,coefficient_mc_se_fb=se,
                            transfer_for_union_bound_to_reach_gap=joint,
                            transfer_using_coefficient_plus_one_se=remaining/(c+se))
                ids=str(key).split('+')
                if len(ids)==2 and ids[0]==ids[1]:
                    result['per_object_if_identical_independent']=np.sqrt(joint)
                    result['per_object_if_maximally_correlated']=joint
                results.append(result)
    return windows,results


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--scenario',default='simulated')
    p.add_argument('--joint',type=Path,default=HERE/'simultaneous-backgrounds.json')
    p.add_argument('--output',type=Path,default=HERE/'instrumental-sweep.json')
    a=p.parse_args()
    joint=json.loads(a.joint.read_text())
    if joint['scenario']!=a.scenario:raise ValueError('Incompatible joint background file')
    onoff=OnOff('combined',a.scenario);p0=joint['photon_null_transfer']['fraction_ceiling']
    electron=joint['electron_stress']['conservative_sum_fb'];gap=max(0.,onoff.s4-electron)
    windows,coefficients=opportunity_coefficients(onoff.model,gap)
    es=effective_exposure(HIST/'fourlepton/hf.json');n=len(onoff.model.mass)
    photon=OnOff('diphoton',a.scenario);photon.p0=p0
    reference={p:photon.exposure(p,ALPHA/n)['luminosity_fb_inv'] for p in (.5,.9)}
    rows=[]
    for extra in sorted(set([0.,min(.1,gap),min(.25,gap),min(.4,gap),gap,max(1.,gap)])):
        cap=electron+extra
        result=[]
        if extra<gap:
            result=optimized(onoff,a.scenario,es,p0,cap,[(n,p) for p in (.5,.9)])
        for p in (.5,.9):
            mixed=next((r['luminosity_fb_inv'] for r in result if r['target_power']==p),None)
            best=mixed if mixed is not None and mixed<reference[p] else reference[p]
            rows.append(dict(additional_instrumental_cap_fb=extra,total_instrumental_cap_fb=cap,power=p,
                             joint_sufficient_fb_inv=mixed,photon_only_sufficient_fb_inv=reference[p],
                             predeclared_preferred_sufficient_fb_inv=best,design_months=1.2*best))
    a.output.write_text(json.dumps(dict(scenario=a.scenario,signal_fb=onoff.s4,electron_upper_fb=electron,
        additional_background_indistinguishable_from_signal_fb=gap,windows_gev=windows,tests=rows,
        source_opportunity_coefficients=coefficients,
        interpretation='The combined test pools the lepton counts in the three separate flavour windows. At total unknown instrumental rate equal to the signal the aggregate signal-plus-background lepton count is exactly reproducible under the null. For each added rate cap the test with the lower required exposure can be selected before examining data. A photon-only test covers arbitrary uncalibrated lepton contamination.',
        coefficient_scope='Each coefficient sums eligible charge assignments grouped by the source shower and is an upper opportunity count. The product with a per-assignment joint fake probability upper bound gives an upper yield by the union bound. Reaching the rate gap with that product is necessary for this source alone to account for it and insufficient to establish an actual event yield. Alternative visible fractions, multiple assignments, and possible source overlap preclude adding all entries. The finite-source errors do not measure identification or conversion efficiencies. ge+ge uses distinct photons each reconstructed as one electron, and does not model two tracks from the same conversion.'),indent=2,allow_nan=False)+'\n')


if __name__=='__main__':main()
