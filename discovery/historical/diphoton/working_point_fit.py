"""Test the known photon-identification transition in independent mass sidebands."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from background import CORE, EDGES, assemble
from sidebands import CENTRES, scan_one

HERE=Path(__file__).resolve().parent


def peak_efficiency(mass, rates):
    """Estimate the selection step using only training sidebands and known photon efficiencies."""
    side=(CENTRES>=max(70.,mass-20.)) & (CENTRES<min(170.,mass+35.)) & (np.abs(CENTRES-mass)>=5.)
    fraction=np.maximum(0,np.minimum(EDGES[1:],101.1876)-np.maximum(EDGES[:-1],81.1876))/np.diff(EDGES)
    total=0.
    weighted=np.zeros_like(fraction)
    for proc,nphotons in [(CORE[0],2),(CORE[1],1),(CORE[2],2),(CORE[3],0)]:
        eff=1+fraction*((.86/.96)**nphotons-1.)
        pre_step=np.sum(rates[proc][side]/eff[side])
        weighted+=pre_step*eff
        total+=pre_step
    return weighted/total


def run(base,output):
    with (base/'signal-spectra.csv').open() as f:
        signal=np.array([sum(float(v) for k,v in row.items() if k not in ('selection','low_gev','high_gev'))
                         for row in csv.DictReader(f) if row['selection']=='gem_approximation'])
    signal=np.maximum(signal,0.)*signal.sum()/np.maximum(signal,0.).sum()
    widths=np.genfromtxt(HERE.parent/'gem/mass-response.csv',delimiter=',',names=True)
    rows=[]
    for scenario in ('nominal','gem_fake_stress','born_mixture'):
        halves={}
        for half in ('a','b'):
            r,c,shared,_=assemble(base,scenario,half)
            keys=CORE[:4]
            halves[half]=(r,(sum(r[k] for k in keys),sum(c[k] for k in keys),shared[CORE[2]]))
        for ma in np.arange(80.,160.1,.5):
            ratio=np.interp(ma,widths['mass_gev'],widths['core_width_gev'])/np.interp(125,widths['mass_gev'],widths['core_width_gev'])
            for train,test in [('a','b'),('b','a')]:
                rates,t=halves[train]
                amp,se,response=scan_one(ma,2,t,halves[test][1],signal,ratio,peak_efficiency(ma,rates))
                rows.append(dict(scenario=scenario,training=train,mass_gev=ma,bias=amp,mc_se=se,
                                 absolute_plus_se=abs(amp)+se,injected_response=response))
    output.mkdir(parents=True,exist_ok=True)
    with (output/'working-point-fit.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    result={}
    for scenario in sorted({r['scenario'] for r in rows}):
        by_scenario=[r for r in rows if r['scenario']==scenario]
        result[scenario]={}
        for name,lo,hi in [('near_z',80,105),('at_125',125,125),('full_scan',80,160)]:
            result[scenario][name]=max((r for r in by_scenario if lo<=r['mass_gev']<=hi),key=lambda r:r['absolute_plus_se'])
    (output/'working-point-fit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,default=HERE)
    p.add_argument('--output',type=Path,default=HERE)
    a=p.parse_args()
    run(a.input,a.output)
