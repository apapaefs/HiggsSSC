"""Fit the photon continuum in held-out MC and measure its signal-shaped residual."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from background import assemble, EDGES, CORE

HERE=Path(__file__).resolve().parent
CENTRES=(EDGES[:-1]+EDGES[1:])/2


def scan_one(mass,degree,train,test,signal,width_ratio,efficiency=None):
    lo=max(70.,mass-20.)
    hi=min(170.,mass+35.)
    central=np.abs(CENTRES-mass)<5.
    side=(CENTRES>=lo)&(CENTRES<hi)&~central
    s,test_cov,shared=test
    y,train_cov,_=train
    x=(CENTRES-mass)/25.
    z=np.diff(np.clip(EDGES,91.1876-10.,91.1876+10.))
    terms=[x**k for k in range(degree+1)]
    if efficiency is None:
        terms.append(z)
    basis=np.column_stack(terms)
    # The independent same-sign MC weights can lead to correlated neighbouring
    # bins. Whiten the fit by the exported source-collision covariance.
    iss=np.ix_(side,side)
    L=np.linalg.cholesky(train_cov[iss])
    W=np.linalg.solve(L,np.eye(L.shape[0]))
    X=basis[side]
    # Constant or absent Z columns have no extra parameter in this window.
    _,sv,v=np.linalg.svd(W@X,full_matrices=False)
    B=basis@v[sv>sv[0]*1.e-10].T
    X=B[side]
    pars=np.linalg.lstsq(X,np.log(np.maximum(y[side],1.e-3)),rcond=None)[0]
    def curve(b):
        smooth=np.exp(np.clip(B@b,-50,50))
        return smooth if efficiency is None else smooth*efficiency
    def solve(obs,b):
        return least_squares(lambda a: W@(curve(a)[side]-obs),b,
            jac=lambda a: W@(curve(a)[side,None]*X),max_nfev=250,ftol=1.e-11,xtol=1.e-11,gtol=1.e-11).x
    pars=solve(y[side],pars)
    prediction=curve(pars)
    J=prediction[:,None]*B
    deriv=J[central]@np.linalg.pinv(W@J[side],rcond=1.e-12)@W
    cov=test_cov[np.ix_(central,central)] + deriv@train_cov[iss]@deriv.T
    cross=shared[np.ix_(central,side)]@deriv.T
    cov=cov-cross-cross.T
    # Shift and dilate the measured 125 GeV template for a test at another mass.
    cdf=np.r_[0.,np.cumsum(signal)]
    shift=125.+(EDGES-mass)/width_ratio
    h=np.diff(np.interp(shift,EDGES,cdf))
    # A real signal contributes to both the withheld window and the sidebands.
    peak=h[central]-deriv@h[side]
    weighted=np.linalg.solve(cov,peak)
    d=weighted@peak
    amp=(s[central]-prediction[central])@weighted/d
    pred_injected=curve(solve(y[side]+h[side],pars))[central]
    recovery=((s[central]+h[central]-pred_injected)@weighted/d)-amp
    return float(amp),float(d**-.5),float(recovery)


def inputs(base,variant,half):
    r,c,shared,_=assemble(base,variant,half)
    # Include the gluon box in the fit. The dielectron peak and rare processes
    # have separate templates and cancel in this shape-closure comparison.
    free=[k for k in CORE if k!="bkg_dy_ee"]
    return sum(r[k] for k in free),sum(c[k] for k in free),shared["bkg_loop_gg_aa"]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,default=HERE)
    p.add_argument("--output",type=Path,default=HERE)
    a=p.parse_args()
    a.output.mkdir(parents=True,exist_ok=True)
    with (a.input/"signal-spectra.csv").open() as stream:
        signal=np.array([sum(float(v) for k,v in r.items() if k not in ("selection","low_gev","high_gev"))
                         for r in csv.DictReader(stream) if r["selection"]=="gem_approximation"])
    widths=np.genfromtxt(HERE.parent/"gem/mass-response.csv",delimiter=",",names=True)
    signal=np.maximum(signal,0.)*signal.sum()/np.maximum(signal,0.).sum()
    rows=[]
    for variant in ("nominal","born_mixture","gem_fake_stress","jet_veto","mass_dependent_isolation"):
        a1,b1=(inputs(a.input,variant,k) for k in ("a","b"))
        both=inputs(a.input,variant,"all")
        for degree in (2,3):
            for name,train,test in (("a_to_b",a1,b1),("b_to_a",b1,a1),("pooled",both,(*both[:2],both[1]))):
                for mass in np.arange(80.,160.01,.5):
                    ratio=np.interp(mass,widths["mass_gev"],widths["core_width_gev"])/np.interp(125,widths["mass_gev"],widths["core_width_gev"])
                    mu,se,inj=scan_one(mass,degree,train,test,signal,ratio)
                    rows.append(dict(scenario=variant,degree=degree,samples=name,mass_gev=mass,
                                     spurious=mu,mc_se=se,absolute_plus_se=abs(mu)+se,injected_response=inj))
    with (a.output/"sidebands.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    at125=[v for v in rows if v["mass_gev"]==125.]
    summary=dict(target=.2,reference="seven-mode GEM-selected 125 GeV signal",at_125=at125,
                 all_125_checks_pass=all(r["absolute_plus_se"]<.2 for r in at125),
                 scan_masses=161)
    (a.output/"sidebands.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
