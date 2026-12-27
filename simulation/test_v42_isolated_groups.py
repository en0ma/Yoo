import unittest
import numpy as np
import v42_isolated_groups as v
from v41_localized_distributed import mirror,force,encounter_gain,covariance
from v40_multimode_force import moments

class V42Tests(unittest.TestCase):
    def test_single_absorber(self):
        m=dict(R=np.zeros((1,len(v.WL))),A=np.ones((1,len(v.WL))),weights=np.array([1.]),cos=np.array([1.]))
        hot,cold,gain=force(m,v.NOMINAL,.012,10000,0.)
        self.assertEqual(gain,.5)
        self.assertGreater(cold,0)
    def test_graph_covariance(self):
        n=3;k=1e-5;kc=2e-4;ke=1e-6
        eig,U,V=v.graph(n,k,kc,ke)
        L=np.diag([1,2,1])-np.eye(n,k=1)-np.eye(n,k=-1)
        X=U@np.diag(eig)@U.T
        K=np.kron(X,np.eye(n))+np.kron(np.eye(2*n),kc*L)
        np.testing.assert_allclose(V.ravel(),np.diag(np.linalg.inv(K)),rtol=1e-11)
        self.assertTrue(np.all(V>=1/(2*n*n*k)))
    def test_isolated_group_zero_mode(self):
        eig,U,V=v.graph(3,1e-5,2e-3,0.)
        self.assertAlmostEqual(eig[0],eig[1])
        self.assertGreaterEqual(V.min(),1/(9*1e-5))
        self.assertAlmostEqual(V[:3].mean()*v.KB*358.15,covariance(3,1e-5,2e-3,358.15)[0],places=20)
    def test_aligned_and_straddled(self):
        eig,U,_=v.graph(4,1.,1e6,0.)
        a=v.modal_state(eig,U,1.,1.,.1,1.,np.arange(8)<4)
        np.testing.assert_allclose(a[:4],1.,atol=1e-9)
        np.testing.assert_allclose(a[4:],.1,atol=1e-9)
        b=v.modal_state(eig,U,1.,1.,.1,1.,np.arange(8)<2)
        self.assertAlmostEqual(b[:4].mean(),.55,places=9)
        self.assertGreater(b[2],.54)
    def test_variance_ceiling(self):
        q=.1*1.8*700e-9/(4*np.pi)
        x=v.weak_variance_limit(q,1,.012,1e-4)
        self.assertGreater(x,0.)
        s=4*np.pi/v.WL;m=moments(*v.NOMINAL)
        self.assertAlmostEqual(v.optical(q,x,s,.012,1-1e-4,m)['T_selected'].min(),.95,places=8)
    def test_recovery_and_local_optical(self):
        k=1.;eig,U,_=v.graph(2,k,1.,0.)
        b=np.arange(4)<2
        q=v.modal_state(eig,U,k,1.,.1,1.,b,100,True)
        np.testing.assert_allclose(q,.1,atol=1e-10)
        rr,t,w=v.site_optical(np.array([1e-8]),np.array([[1e-18]]),1,.012,1e-4)
        x=v.optical(1e-8,1e-18,4*np.pi/v.WL,.012,1-1e-4,moments(*v.NOMINAL))
        np.testing.assert_allclose(rr[0,0],x['R'])
        np.testing.assert_allclose(w[0,0],x['T_selected'])
if __name__=='__main__':unittest.main()
