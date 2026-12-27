import math
import unittest
import numpy as np
import v41_localized_distributed as v

class V41Tests(unittest.TestCase):
    def test_empty_and_lossless_stack(self):
        for pol in ('TE','TM'):
            r,t=v.stack_rt([],v.WL,.4,pol)
            np.testing.assert_allclose(r,0,atol=1e-15)
            np.testing.assert_allclose(t,1)
            r,t=v.stack_rt(v.layers('tantala','chirped',24),v.WL,.4,pol)
            np.testing.assert_allclose(r+t,1,atol=1e-12)
    def test_quarterwave_center(self):
        n=6; hi=v.MATERIALS['tantala'][0];lo=v.LOW[0]
        r,_=v.stack_rt(v.layers('tantala','quarter',n),np.array([550e-9]))
        y=(hi/lo)**(2*n)
        self.assertAlmostEqual(r[0],((y-1)/(y+1))**2,places=13)
    def test_silver_is_passive(self):
        for pol in ('TE','TM'):
            r,t=v.stack_rt([('silver',50e-9,10490)],v.WL,.35,pol)
            self.assertTrue(np.all(r+t<=1+1e-12))
            self.assertTrue(np.all(r+t<1))
    def test_gain(self):
        r=np.array([0.,.9,1.])
        np.testing.assert_allclose(v.encounter_gain(r,4,0),r*(1+r+r*r+r**3))
        self.assertAlmostEqual(v.encounter_gain(np.array([1.]),10000,1e-4)[0],6321.38953567,places=6)
    def test_focus_and_mass(self):
        a=v.mirror('tantala','quarter',6,.3,.25)
        b=v.mirror('tantala','quarter',6,.6,.25)
        self.assertAlmostEqual(b['mass_kg']/a['mass_kg'],4)
        self.assertGreater(b['clip_min'],a['clip_min'])
        self.assertLess(a['closure'],1e-10)
    def test_covariance_exact_and_bound(self):
        n=4;k=2e-6;kc=9e-5;T=358.15
        L=np.diag([1]+[2]*(n-2)+[1])-np.eye(n,k=1)-np.eye(n,k=-1)
        mat=k*np.eye(n*n)+kc*(np.kron(L,np.eye(n))+np.kron(np.eye(n),L))
        diag=v.KB*T*np.diag(np.linalg.inv(mat))
        avg,bound,corner=v.covariance(n,k,kc,T)
        self.assertAlmostEqual(avg/diag.mean(),1,places=12)
        self.assertAlmostEqual(corner/diag[0],1,places=12)
        self.assertGreaterEqual(bound,diag.max()*(1-1e-12))
        self.assertAlmostEqual(v.covariance(1,k,kc,T)[1],v.KB*T/k)
    def test_mode_uniform_and_dark_limit(self):
        z=v.nonuniform(8,1.,0.,1e-6,2.,.2)
        self.assertAlmostEqual(z['steady']['bright_min'],1,places=12)
        self.assertAlmostEqual(z['steady']['dark_max'],.1,places=12)
        z=v.nonuniform(8,1.,1e9,1e-6,2.,.2)
        self.assertAlmostEqual(z['steady']['bright_mean'],.55,places=6)
        self.assertAlmostEqual(z['steady']['dark_mean'],.55,places=6)
    def test_coupling_adds_mass_not_uniform_stiffness(self):
        m=v.mirror('tantala','quarter',6,.6,.5,True)
        a=v.evaluate(m,v.NOMINAL,.012,100,1,1,0)
        b=v.evaluate(m,v.NOMINAL,.012,100,1,8,1e-14)
        self.assertEqual(a['k_N_m'],b['k_N_m'])
        self.assertGreater(b['t90_s'],a['t90_s'])
        self.assertLess(b['elastic_speed_m_s'],math.sqrt(v.E_LINK/v.RHO_LINK))
    def test_cross_angular_leakage(self):
        a=v.cross_channel(0,.1,1.8,1,.012,1e-4)
        b=v.cross_channel(10,.1,1.8,1,.012,1e-4)
        self.assertGreater(a['weak_T_min'],.95)
        self.assertLess(b['weak_T_min'],.95)
    def test_optical_lower_bound(self):
        from v40_multimode_force import optical
        q=1.8*700e-9/(4*np.pi);var=1e-16;tap=.012
        a=v.coherent_metrics(v.NOMINAL,q,q/10,q,q/10,var,1,tap,1e-4)
        exact=optical(q,var,4*np.pi/v.WL,tap,1-1e-4,v.moments(*v.NOMINAL))
        self.assertLessEqual(a['R'],exact['R'].min()+1e-12)
        self.assertLessEqual(a['T_hot'],exact['T'].min()+1e-12)

    def test_force_bound_and_weak_ratio(self):
        # Perfect intercepted specular mirror, no angular cone tilt.
        m=dict(R=np.ones((1,len(v.WL))),A=np.zeros((1,len(v.WL))),weights=np.array([1.]),cos=np.array([1.]))
        g,b,*_=v.moments(*v.NOMINAL)
        P=v.IRR*v.NOMINAL[0]*v.NOMINAL[1]
        for n in (1,100,10000):
            hot,cold,gain=v.force(m,v.NOMINAL,.012,n,0.)
            self.assertAlmostEqual(hot/(2*.012*P*n/v.C),float(np.mean(g+.1*b)),places=13)
            self.assertAlmostEqual(cold/hot,float(np.mean(.1*g+.1*b)/np.mean(g+.1*b)),places=13)
            self.assertLessEqual(hot,2*.012*P*1.1*n/v.C)
            self.assertEqual(gain,n)

if __name__=='__main__':unittest.main()
