"""Conservative on-grid reach for four-lepton background with a control upper limit."""
import argparse
import json
from pathlib import Path

import numpy as np

from scan import ALPHA, HERE, Search


def sufficient(channel,scenario,upper,prompt_pack=None):
    model=Search(channel,scenario)
    j=model.anchor
    for comp in model.comp:
        if comp['idx']==1:
            edges=comp['edges'][[comp['lo'][j],comp['hi'][j]]]
            if edges[0]<120 or edges[1]>130:
                raise ValueError('Reference window extends outside the control interval')
    # All 125 GeV 4l windows sit within 120--130 GeV. Allow the full upper
    # limit in them. The largest H0 mean and smallest H1 mean give size and
    # power bounds valid for each rate between zero and the supplied bound.
    if prompt_pack is not None and scenario.startswith('simulated'):
        # Replace the central rare spectrum already included in this scenario
        # before applying the range, using the independently modeled continuum.
        continuum=Search('fourlepton','gem')
        model.b[j,1]=continuum.b[continuum.anchor,1]
    model.b[j,1]+=upper
    model.true[j,1]-=upper
    if model.true[j,1]<=0:
        if channel=='fourlepton':return []
        model.b[j,1]=model.true[j,1]=0.
    model.llr[j]=np.log1p(np.divide(model.true[j],model.b[j],out=np.zeros(2),where=model.b[j]>0))
    result=[]
    for power in (.5,.9):
        for multiplicity in (1,len(model.mass)):
            lumi=model.local_cross(power,ALPHA/multiplicity)
            result.append(dict(channel=channel,requested_power=power,mass_hypotheses=multiplicity,
                               sufficient_fb_inv=lumi,design_months=1.2*lumi))
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('control_file',type=Path)
    p.add_argument('--prompt-control',type=Path)
    p.add_argument('--scenario',default='gem')
    p.add_argument('--output',type=Path,default=HERE/'heavy-flavour-bound.json')
    a=p.parse_args()
    value=json.loads(a.control_file.read_text())
    upper=value['joint_95_upper_fb']['(120, 130)']
    details={'zbb_tt95_fb':upper}
    prompt=None
    if a.prompt_control:
        prompt=json.loads(a.prompt_control.read_text())
        rare_upper=prompt['summary']['120-130']['prompt_simultaneous95_upper_fb']
        upper+=rare_upper
        details['prompt_simultaneous95_fb']=rare_upper
    rows=[]
    for c in ('fourlepton','combined'):rows.extend(sufficient(c,a.scenario,upper,prompt))
    a.output.write_text(json.dumps(dict(scenario=a.scenario,control_upper_fb=upper,
        control_bounds=details,simultaneous_coverage_at_least=(.90 if prompt else .95),
        processes=list(value['processes']),conditional_on_upper_limit=True,sufficient_exposures=rows),indent=2)+'\n')


if __name__=='__main__':main()
