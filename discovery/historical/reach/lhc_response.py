"""Express the two Run 1 method discrepancies as effective channel-strength variations."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr,xlogy

HERE=Path(__file__).resolve().parent


def effective(signal,bg,target):
    def z(mu):
        return np.sqrt(2*np.sum(xlogy(bg+mu*signal,1+mu*signal/bg)-mu*signal))
    return dict(our_local_z=z(1.),published_local_z=target,relative_signal_for_equal_z=brentq(lambda s:z(s)-target,.2,3.))


def calculate():
    lhc=HERE.parent/'lhc'
    bins=np.linspace(-20,20,801)
    with (lhc/'cms-diphoton-categories.csv').open() as f:rows=list(csv.DictReader(f))
    signal=np.concatenate([float(r["n_signal"])*np.diff(ndtr(bins/float(r["sigma_eff_gev"]))) for r in rows])
    bg=np.concatenate([float(r["bkg_events_per_gev"])*np.diff(bins) for r in rows])
    target=json.loads((lhc/'results.json').read_text())['cms_published_local_expected_125p5']
    photon=effective(signal,bg,target['diphoton'])
    data=json.loads((lhc/'cms-opendata.json').read_text())
    signal=[];bg=[]
    for energy,L in [('7',5.1),('8',5.3)]:
        for flavour in ('4e','4mu','2mu2e'):
            s=data["rates_and_counts"][energy][flavour+"/mass_shape"]
            signal.extend(L*np.array(s["higgs_fb"]))
            bg.extend(L*sum(np.array(s[k]) for k in ("zz_fb","dy_fb","ttbar_fb")))
    leps=effective(np.array(signal),np.array(bg),target['fourlepton'])
    return dict(diphoton=photon,fourlepton=leps,
                interpretation='Effective channel signal scaling that matches the 125.5 GeV CMS local projection with the 125 GeV open-data reconstruction. Hypothetical SSC transfer of the method discrepancy.')


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--output",type=Path,default=HERE/'lhc-response.json')
    a=p.parse_args();a.output.write_text(json.dumps(calculate(),indent=2)+"\n")
