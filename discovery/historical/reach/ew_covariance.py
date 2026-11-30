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


def direction(flavour,edges,mask,covariance):
    h=np.concatenate(mask)
    v=float(h@covariance@h)
    return covariance@h/np.sqrt(v) if v>0 else np.zeros_like(h)
