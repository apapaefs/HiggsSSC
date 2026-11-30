"""Check discrete local calibration, sideband conditioning and shared-bin covariance."""
import unittest

import numpy as np
from scipy.stats import binom,poisson

from scan import Search
from sideband_power import OnOff


class CountTests(unittest.TestCase):
    def test_two_channel_poisson_power(self):
        model=object.__new__(Search)
        model.anchor=0;model.b=np.array([[1.2,.7]]);model.true=np.array([[2.7,1.5]])
        model.llr=np.log1p(model.true/model.b)
        k=np.arange(45)
        score=(model.llr[0,0]*k[:,None]+model.llr[0,1]*k).ravel()
        order=np.argsort(-score,kind='stable')
        p0=np.outer(poisson.pmf(k,1.2),poisson.pmf(k,.7)).ravel()[order]
        p1=np.outer(poisson.pmf(k,3.9),poisson.pmf(k,2.2)).ravel()[order]
        ref=p1[np.cumsum(p0)<=.01].sum()
        self.assertAlmostEqual(model.unit_power(1.,.01),ref,places=10)

    def test_unknown_normalization(self):
        model=object.__new__(OnOff)
        model.bb=np.array([1.,4.]);model.sb=np.array([2.,0.]);model.b4=0.
        model.p0=.2;model.p1=3/7
        self.assertAlmostEqual(model.power(1.,.1),sum(poisson.pmf(n,7)*binom.sf(
            binom.isf(.1,n,.2),n,3/7) for n in range(80)),places=9)
        for multiplier in (.5,1.,3.):
            size=sum(poisson.pmf(n,5*multiplier)*binom.sf(binom.isf(.1,n,.2),n,.2) for n in range(100))
            self.assertLessEqual(size,.1)

    def test_empty_auxiliary_maximum(self):
        from auxiliary_power import Auxiliary
        m=object.__new__(Auxiliary);m.b4=.2;m.s4=1.;m.tau=7.;m.channel="fourlepton"
        null,_,_,_=m.lepton_laws(2.,.05)
        for fake in (0.,.2,3.):
            model=poisson.pmf(np.arange(len(null)),2*(m.b4+fake))*np.exp(-m.tau*fake)
            self.assertTrue(np.all(model<=null+1e-13))
        self.assertIsNone(m.exposure(.5,1e-8)["luminosity_fb_inv"])

    def test_sideband_local_null(self):
        from sideband_scan import SidebandScan
        b=np.array([1.4,2.2,.4]);w=np.array([.8,-.3,.95])
        k=np.arange(30);ph=poisson.pmf(k,b[0]);off=poisson.pmf(k,b[1]);leps=poisson.pmf(k,b[2])
        indicator=w[0]*k[:,None,None]+w[1]*k[None,:,None]+w[2]*k[None,None,:]>3.124
        reference=np.sum(indicator*ph[:,None,None]*off[None,:,None]*leps[None,None,:])
        self.assertAlmostEqual(SidebandScan.tail(b,3.124,w,0.),reference,places=12)

    def test_profiled_instrumental_interval(self):
        from simultaneous import lepton_score
        b=.15;s=1.6;tau=5.49;gmax=1.1;lumi=3.
        k=np.arange(35)
        envelope=np.exp(poisson.logpmf(k,lumi*(b+s))-lepton_score(k,lumi,b,s,tau,gmax))
        for g in np.linspace(0,gmax,7):
            for f in np.linspace(0.,1.8,17):
                self.assertTrue(np.all(poisson.pmf(k,lumi*(b+g+f))*np.exp(-tau*f)<=envelope+1e-13))

    def test_binomial_lookup_tails(self):
        from sideband_power import survival_table
        n=np.array([1,12,80,420,12800]);p=.109
        k=np.arange(-15,251)[None,:]+np.rint(n*p).astype(int)[:,None]
        result=survival_table(n,p,k.min(axis=1),k.max(axis=1))(k)
        np.testing.assert_allclose(result,binom.sf(k-1,n[:,None],p),rtol=1e-11,atol=1e-17)

    def test_weighted_shared_hard_integral(self):
        from ew_covariance import components
        pack=dict(scope='full_madgraph_ew_importance',flavours=['4e','4mu'],mass_edges_gev=[120.,130.],
                  shared_normalizations=[dict(id='shared',derivatives_fb={'ew4ljj_4e':[(0,.2)],
                                                                          'ew4ljj_4mu':[(1,.3)]})],
                  prompt_samples=[dict(generation={'name':'ew4ljj_4e'},rates_fb=[(0,2.)],source_covariance_fb2=[(0,0,.04)]),
                                  dict(generation={'name':'ew4ljj_4mu'},rates_fb=[(1,3.)],source_covariance_fb2=[(1,1,.09)])])
        rates,source,hard,_=components(pack)
        np.testing.assert_allclose(rates,[2.,3.]);np.testing.assert_allclose(source,np.diag([.04,.09]))
        self.assertAlmostEqual(hard[0,1],.06)
        self.assertAlmostEqual((source+hard).sum(),.38)

    def test_scan_overlaps(self):
        m=Search('diphoton','gem')
        c=m.comp[0];i=m.anchor
        # A common random Poisson mass spectrum gives this covariance between
        # adjacent window counts. It must lie strictly between 0 and Var(N0).
        shared=np.sum(c['b'][c['mask'][i]&c['mask'][i+1]])
        self.assertGreater(shared,0.)
        self.assertLess(shared,c['bw'][i])


if __name__=='__main__':unittest.main()
