"""Project the source Monte Carlo covariances through the actual 125 GeV counting windows."""
import json

import numpy as np

from inputs import HIST,MODES,fourlepton_files
from ew_covariance import shared_covariance


def peak_statistics(model,scenario):
    gamma=model.model.comp[0]
    with np.load(HIST/'diphoton/signal-covariance.npz') as f:
        fine=gamma['edges'];edges=f['edges'];nb=len(edges)-1
        basis=np.maximum(0,np.minimum(fine[1:,None],edges[None,1:])-np.maximum(fine[:-1,None],edges[None,:-1]))/np.diff(edges)
        weights=np.column_stack([basis[model.on].sum(axis=0),basis[model.side].sum(axis=0)])
        i=len(f['stages'])
        signal=sum(f[m][i:i+nb,i:i+nb] for m in MODES)
        gamma_sig=weights.T@signal@weights
    with np.load(HIST/'diphoton/background-variations.npz') as f:
        np.testing.assert_array_equal(edges,f['edges'])
        gamma_bkg=weights.T@f['nominal_cov']@weights
    archive,rare=fourlepton_files(scenario)
    arc=json.loads(archive.read_text())
    regions=[next(c['mask'][model.model.anchor] for c in model.model.comp if c['name']==flavour)
             for flavour in arc['flavours']]
    mask=np.concatenate(regions)
    variance={'signal':0.,'irreducible':0.}
    samples=list(arc['samples'])
    if scenario!='simulated_continuum4l':
        pack=json.loads(rare.read_text())
        hard=shared_covariance(pack)
        variance['irreducible']+=float(mask@hard@mask)
        samples.extend(dict(category='irreducible',source_covariance_fb2=row['source_covariance_fb2']) for row in pack['prompt_samples'])
    for source in samples:
        var=sum(v*(1 if i==j else 2) for i,j,v in source['source_covariance_fb2'] if mask[i] and mask[j])
        variance[source['category']]+=var
    return dict(diphoton_signal_on_side_covariance_fb2=gamma_sig.tolist(),
                diphoton_background_on_side_covariance_fb2=gamma_bkg.tolist(),
                fourlepton_signal_variance_fb2=variance['signal'],fourlepton_background_variance_fb2=variance['irreducible'])


def shift_model(model,raw,direction):
    # A source-covariance shift along the signal-window yield changes the
    # sideband by its measured covariance with the peak. The background
    # shift is a common on/off normalization whose magnitude is the peak SE.
    cov=np.array(raw['diphoton_signal_on_side_covariance_fb2'])
    model.sb=model.sb+direction*cov[0]/np.sqrt(cov[0,0])
    frac=np.sqrt(raw['diphoton_background_on_side_covariance_fb2'][0][0])/model.bb[0]
    model.bb=model.bb*(1-direction*frac)
    model.s4+=direction*np.sqrt(raw['fourlepton_signal_variance_fb2'])
    model.b4-=direction*np.sqrt(raw['fourlepton_background_variance_fb2'])
    if min(model.s4,model.b4,*model.sb,*model.bb)<0:
        raise ValueError('Peak MC variation produces negative rates')
    model.p1=(model.bb[0]+model.sb[0])/sum(model.bb+model.sb)
