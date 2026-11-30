"""Propagate the electroweak importance-sample covariance and shared hard integrals."""
import numpy as np


def shared_covariance(pack):
    cells=len(pack['flavours'])*(len(pack['mass_edges_gev'])-1)
    out=np.zeros((cells,cells))
    if pack.get('scope')!='full_madgraph_ew_importance':
        return out
    if 'shared_normalizations' not in pack:
        raise ValueError('Weighted EW proposal normalization covariance has not been supplied')
    seen=set()
    for nuisance in pack['shared_normalizations']:
        name=nuisance['id']
        if name in seen:raise ValueError('Repeated hard integration nuisance')
        seen.add(name)
        moves=np.zeros(cells)
        for source,derivative in nuisance['derivatives_fb'].items():
            if not source.startswith('ew4ljj'):raise ValueError('Unexpected shared normalization source')
            for i,y in derivative:moves[i]+=y
        out+=np.outer(moves,moves)
    return out


def components(pack):
    hard=shared_covariance(pack)
    event=np.zeros_like(hard);total=np.zeros(len(hard));separate={}
    for row in pack['prompt_samples']:
        sample=row['generation']['name']
        if not sample.startswith('ew4ljj'):continue
        rate=np.zeros(len(hard))
        for i,v in row['rates_fb']:rate[i]+=v
        total+=rate;separate[sample]=rate
        for i,j,v in row['source_covariance_fb2']:
            event[i,j]+=v
            if i!=j:event[j,i]+=v
    return total,event,hard,separate


def direction(mask,covariance):
    h=np.concatenate(mask)
    v=float(h@covariance@h)
    return covariance@h/np.sqrt(v) if v>0 else np.zeros_like(h)


def dominant_source(pack):
    import hashlib
    import json
    from inputs import HIST
    file=HIST/'fourlepton_controls/importance-candidates.npz'
    if hashlib.sha256(file.read_bytes()).hexdigest()!=pack['weighted_source_packet_sha256']:
        raise ValueError('Weighted hard-event archive differs from EW spectra')
    with np.load(file) as f:
        rows=f['mass'];metadata=json.loads(str(f['metadata']))
    fractions={s['case']:s['normalization_weight'] for src in pack['prompt_samples'] if src['generation']['name'].startswith('ew4ljj')
               for s in src['importance_strata']}
    weight=rows['rate_fb']*np.array([fractions[r['case']] for r in metadata])[rows['case']]
    selected=(110<=rows['mass'])&(rows['mass']<160)
    keys=rows['case'].astype(np.int64)*2**32+rows['source']
    index,inv=np.unique(keys[selected],return_inverse=True)
    totals=np.bincount(inv,weights=weight[selected]);imax=np.argmax(totals)
    key=index[imax];source=keys==key
    edges=np.array(pack['mass_edges_gev']);nb=len(edges)-1
    cells=nb*rows['flavour'][source].astype(int)+np.searchsorted(edges,rows['mass'][source],side='right')-1
    rates=np.bincount(cells,weights=weight[source],minlength=nb*len(pack['flavours']))
    return rates,dict(case=metadata[key//2**32]['case'],source=int(key%2**32),selected_weight_fb=totals[imax],
                      fraction_of_110_160=totals[imax]/totals.sum(),reconstructed_masses_gev=rows['mass'][source].tolist())
