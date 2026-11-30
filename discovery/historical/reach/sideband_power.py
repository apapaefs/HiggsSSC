"""Exact conditional power of a 125 GeV photon sideband counting experiment."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.stats import binom,poisson

from scan import ALPHA,HERE,Search


def survival_table(n,p,lower,upper):
    """Tabulate P(K>=k) between two integer limits for each independent n."""
    mode=np.floor((n+1)*p).astype(int)
    low=int(min(0,np.min(lower-mode)))
    high=int(max(0,np.max(upper-mode)))
    offsets=np.arange(low,high+1)
    cells=mode[:,None]+offsets
    center=-low
    probability=np.empty(cells.shape)
    probability[:,center]=binom.pmf(mode,n,p)
    if center:
        k=cells[:,:center]
        ratios=np.where(k>=0,(k+1)*(1-p)/np.maximum(1,n[:,None]-k)/p,0.)
        probability[:,:center]=probability[:,center,None]*np.cumprod(ratios[:,::-1],axis=1)[:,::-1]
    if high:
        k=cells[:,center+1:]
        ratios=np.where(k<=n[:,None],(n[:,None]-k+1)*p/np.maximum(1,k)/(1-p),0.)
        probability[:,center+1:]=probability[:,center,None]*np.cumprod(ratios,axis=1)
    above=binom.sf(cells[:,-1],n,p)
    tail=probability[:,::-1].cumsum(axis=1)[:,::-1]+above[:,None]
    base=mode+low
    return lambda threshold:tail[np.arange(len(n))[:,None],threshold-base[:,None]]


class OnOff:
    def __init__(self,channel,scenario):
        self.model=Search(channel,scenario)
        gamma=self.model.comp[0]
        anchor=self.model.anchor
        lo,hi=gamma['edges'][[gamma['lo'][anchor],gamma['hi'][anchor]]]
        centers=.5*(gamma['edges'][1:]+gamma['edges'][:-1])
        # For tests at other masses both sidebands shift with the hypothesis.
        self.side=((centers>=110)&(centers<lo-2))|((centers>=hi+2)&(centers<140))
        self.on=gamma['mask'][anchor]
        self.sb=np.array([gamma['s'][region].sum() for region in (self.on,self.side)])
        self.bb=np.array([gamma['b'][region].sum() for region in (self.on,self.side)])
        self.s4=self.model.true[anchor,1];self.b4=self.model.b[anchor,1]
        self.p0=self.bb[0]/sum(self.bb)
        self.p1=(self.bb[0]+self.sb[0])/sum(self.bb+self.sb)
        if not 0<self.p0<self.p1<1:raise ValueError('Invalid binomial probabilities')
        self.wg=np.log((self.p1/(1-self.p1))/(self.p0/(1-self.p0)))

    def lepton_laws(self,lumi,alpha):
        k=np.arange(int(poisson.isf(1e-15,lumi*(self.s4+self.b4)))+1)
        null=poisson.pmf(k,lumi*self.b4)
        alt=poisson.pmf(k,lumi*(self.b4+self.s4))
        return null,alt,k*np.log1p(self.s4/self.b4),alpha-poisson.sf(k[-1],lumi*self.b4)

    def critical(self,n,alpha,pn,score,size):
        """Lowest integer photon count accepted as discovery at each N and k."""
        left=self.wg*binom.isf(alpha,n,self.p0)+min(score)-self.wg
        right=self.wg*binom.isf(size/sum(pn),n,self.p0)+max(score)+self.wg
        def integer_threshold(t):
            return np.ceil((t[:,None]-score)/self.wg).astype(int)
        low=np.ceil((left-max(score))/self.wg).astype(int)-2
        high=np.ceil((right-min(score))/self.wg).astype(int)+2
        lookup=survival_table(n,self.p0,low,high)
        for _ in range(26):
            mid=.5*(left+right)
            tail=lookup(integer_threshold(mid))@pn
            left=np.where(tail>size,mid,left)
            right=np.where(tail<=size,mid,right)
        return integer_threshold(right)

    def power(self,lumi,alpha):
        # Conditional on N = N_on+N_side, the photon law is binomial under
        # H0 for every value of the unknown common background normalization.
        mean=lumi*sum(self.bb+self.sb)
        N=np.arange(max(0,int(poisson.ppf(1e-10,mean))),int(poisson.isf(1e-10,mean))+1)
        prob=poisson.pmf(N,mean)
        if self.b4==0:
            cut=binom.isf(alpha,N,self.p0)
            return float(prob@binom.sf(cut,N,self.p1))
        pn,pa,score,size=self.lepton_laws(lumi,alpha)
        # Bound the numerical search over conditional score thresholds even when
        # the lepton score is nonlinear (e.g. an auxiliary event sample).
        power=0.
        # The upper transfer envelope can push the required exposure much
        # higher than the nominal run. Bound memory for the exact binomial
        # sums without changing the tail probabilities.
        group=max(1,min(len(N),192,180000//len(pa)))
        for first in range(0,len(N),group):
            n=N[first:first+group]
            cut=self.critical(n,alpha,pn,score,size)
            rates=binom.sf(cut-1,n[:,None],self.p1)@pa
            power+=prob[first:first+group]@rates
        return float(power)

    def exposure(self,power,alpha):
        lo=.001;hi=1.
        while self.power(hi,alpha)<power:lo=hi;hi*=2
        lumi=brentq(lambda x:self.power(x,alpha)-power,lo,hi,xtol=.002)
        p=self.power(lumi,alpha)
        if p<power:
            lumi+=.003
            p=self.power(lumi,alpha)
        return dict(target_power=power,luminosity_fb_inv=lumi,design_months=1.2*lumi,achieved_power=p)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--scenario',default='gem');p.add_argument('--channel',choices=('diphoton','combined'),required=True)
    p.add_argument('--output',type=Path);a=p.parse_args()
    m=OnOff(a.channel,a.scenario)
    result=dict(conditional_on_shape=True,scenario=a.scenario,channel=a.channel,
                signal_on_side_fb=m.sb.tolist(),background_on_side_fb=m.bb.tolist(),
                fourlepton_signal_fb=m.s4,fourlepton_background_fb=m.b4,tests=[])
    for n in (1,len(m.model.mass)):
        for target in (.5,.9):
            row=m.exposure(target,ALPHA/n)
            row['mass_hypotheses']=n
            result['tests'].append(row)
    path=a.output or HERE/(a.scenario+'-'+a.channel+'-sideband.json')
    path.write_text(json.dumps(result,indent=2)+'\n')
    print(path,[(r['mass_hypotheses'],r['luminosity_fb_inv']) for r in result['tests']],flush=True)


if __name__=='__main__':main()
