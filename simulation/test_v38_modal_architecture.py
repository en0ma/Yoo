import math
import unittest
import numpy as np
import v38_modal_architecture as v

class ModalTests(unittest.TestCase):
    def test_frozen_identical(self):
        a=np.diag([.7,.3])
        r=v.discrimination_bound(a,a)
        self.assertAlmostEqual(r['upper'],.05,places=9)
        self.assertAlmostEqual(r['lower'],.05,places=9)
    def test_frozen_orthogonal(self):
        r=v.discrimination_bound(np.diag([1.,0.]),np.diag([0.,1.]))
        self.assertAlmostEqual(r['upper'],1.)
        self.assertAlmostEqual(r['lower'],1.)
    def test_pure_overlap(self):
        # For pure states overlap |<g|b>|²=c, allowed b leakage beta:
        # optimum (sqrt(c beta)+sqrt((1-c)(1-beta)))² for beta<c.
        c,beta=.6,.05
        g=np.array([[c,math.sqrt(c*(1-c))],[math.sqrt(c*(1-c)),1-c]])
        b=np.diag([1.,0.])
        r=v.discrimination_bound(g,b,beta)
        target=(math.sqrt(c*beta)+math.sqrt((1-c)*(1-beta)))**2
        self.assertAlmostEqual(r['upper'],target,places=9)
        self.assertAlmostEqual(r['lower'],target,places=9)
    def test_gaussian_pupil_convergence(self):
        a=v.bound_case(550e-9,100e-6,.1,.1,n=64)
        b=v.bound_case(550e-9,100e-6,.1,.1,n=128)
        self.assertLess(abs(a['upper']-b['upper']),.002)
        self.assertLess(a['gap'],1e-5)
    def test_router_reciprocal_passive(self):
        ph=np.linspace(-10,10,1000)
        t,r=v.router_amplitudes(ph,.98)
        np.testing.assert_allclose(abs(t)**2+abs(r)**2,.98)
        np.testing.assert_allclose((t.conj()*r+r.conj()*t),0,atol=1e-15)
        self.assertAlmostEqual(abs(v.router_amplitudes(np.pi/2)[1])**2,.5)
    def test_simultaneous_orthogonal(self):
        pg=np.array([[1.,0.],[0.,0.]])
        pb=np.array([[0.,0.],[1.,0.]])
        weights=[(pg,pb,np.array([[1.,0.]]),np.array([[0.,1.]]),np.array([[1.,0.]]),np.array([1.]),np.array([1.]))]*5
        a=v.network(weights,2.1,.001,True)
        self.assertGreater(a['min_R_matched'],.5)
        self.assertGreater(a['min_T_matched'],.999)
        self.assertLess(a['max_energy_error'],1e-14)
    def test_energy_budget(self):
        ph,p=v.phase_budget(1e-16,1.,1.,1e-14,1e-9)
        self.assertAlmostEqual(ph,np.pi/550e-9*1e-16*1e-9/1e-14)
        self.assertEqual(p,1.)
        self.assertLess(v.phase_budget(1e-16,1.,1.,1e-14,1e-9,1.)[0],ph)
    def test_thermal_stats(self):
        self.assertEqual(v.thermal_mzi(0.),0.)
        self.assertAlmostEqual(v.thermal_mzi(np.sqrt(3)),.5625)
        self.assertAlmostEqual(v.thermal_coherent_fraction(np.sqrt(2)),1/3)
        d=v.thermal_simultaneous_demo()
        self.assertLess(abs(d['mean_total_R']-d['theoretical_R']),.003)
        self.assertLess(abs(d['background_correlated_T']-d['theoretical_same_mode_correlated_T']),.03)
        self.assertLess(d['energy_error'],1e-12)
    def test_mechanics(self):
        r=v.mechanical(1e-6,1e-6,1.)
        self.assertFalse(r['necessary_pass'])
        self.assertGreater(r['deficit'],1.)
        self.assertLess(r['cold_T_at_target_k'],.95)
        self.assertGreater(r['t90_s'],.01)
    def test_power_normalization(self):
        g,b,*_=v.modal_weights(550e-9,1e-3,.1,.5,0.,.5)
        self.assertAlmostEqual(float(g.sum()),1.)
        self.assertAlmostEqual(float(b.sum()),1.)
    def test_delay(self):
        self.assertEqual(v.delay_order(1.,1.),(0.,0))
        self.assertGreater(v.delay_order(1.,100.)[1],0)

if __name__=='__main__':unittest.main()
