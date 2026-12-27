import math
import unittest
import numpy as np
import v38_modal_architecture as v38
import v39_passive_amplification as m

class V39(unittest.TestCase):
    def test_unitarity_and_reciprocity(self):
        for push in (False,True):
            for phi in np.linspace(-8,8,15):
                t,r=m.amplitudes(phi,push)
                S=np.array([[t,r],[r,t]])
                np.testing.assert_allclose(S.conj().T@S,np.eye(2),atol=1e-14)
    def test_original_router(self):
        w=[v38.modal_weights(l,100e-6,.02,.5,0.,0.) for l in v38.WL]
        ref=v38.network(w,10.397809497893626,.001,False)
        out=m.optical(w,10.397809497893626,.001)
        self.assertAlmostEqual(ref['min_R_matched'],out['R'],12)
        self.assertAlmostEqual(ref['min_T_matched'],out['T'],12)
    def test_loss_and_same_mode(self):
        w=[v38.modal_weights(l,100e-6,.02,0.,0.,0.) for l in v38.WL]
        for push in (False,True):
            a=m.optical(w,20.,.1,push,True,False,.99)
            self.assertLessEqual(a['R']+a['T'],.99+1e-12)
            self.assertLess(a['score'],1)
            self.assertLess(a['closure'],1e-14)
    def test_lever_virtual_work(self):
        for g in (.01,.1,1,10,100):
            a=m.leverage(.01,1e-6,100,g,1)
            self.assertAlmostEqual(a['k_output'],a['k_input']/g**2)
            self.assertAlmostEqual(a['m_output'],1e-8/g**2)
            self.assertAlmostEqual(a['force']*a['q']/(m.KB*a['T_K']),a['work_kT'])
        a=m.leverage(.01,1e-6,100,1,1)
        b=m.leverage(.01,1e-6,100,1,100)
        self.assertAlmostEqual(a['work_kT']/b['work_kT'],100)
    def test_detail_balance(self):
        a=m.two_state(1e-4,1e-6,100,1,1,6,358.15)
        for key in ('cold','hot'):
            f,r=a[key+'_rates'];p=a[key+'_p']
            self.assertAlmostEqual(f*(1-p),r*p,delta=1e-10*max(f,r))
        self.assertAlmostEqual(a['cold_p'],.04)
        c=m.two_state(1e-4,1e-6,100,1,1,6,253.15)
        self.assertLess(c['cold_p'],a['cold_p'])
        self.assertLessEqual(a['hot_R_at_10ms'],a['hot_R_broadband'])
    def test_quartic(self):
        a=m.quartic(2.,1.,0.)
        self.assertAlmostEqual(a['mean'],0.,12)
        self.assertLess(a['balance'],1e-10)
        self.assertLess(a['edge'],1e-8)
        self.assertGreater(a['gap'],0.)
        b=m.quartic(2.,1.,1e-4)
        self.assertAlmostEqual((b['mean']-a['mean'])/1e-4,a['var'],places=5)
        c=m.quartic(-8.,1.,0.)
        self.assertLess(c['gap'],a['gap'])
    def test_mode_cap(self):
        a=m.leverage(1.,1e-6,100,1,1,mode_limited=True)
        self.assertLess(a['power_W'],7e-9)
        self.assertLess(a['cold_T'],.95)
    def test_quartic_grid(self):
        for a,b,h in ((0.,1.,.1),(-8.,1.,.1),(2.,4.,1.)):
            x=m.quartic(a,b,h,301);y=m.quartic(a,b,h,601)
            self.assertAlmostEqual(x['mean'],y['mean'],places=5)
            self.assertLess(abs(x['gap']/y['gap']-1),.005)

    def test_rank_one(self):
        a=m.rank_one_model(100e-6,30e-6,.02,0.,0.,0.,.1,12.,True,True)
        self.assertLessEqual(a['R']+a['T'],1+1e-12)
        self.assertLess(a['score'],1.)
        b=m.rank_one_model(100e-6,30e-6,.02,.5,0.,0.,.1,0.,True,True)
        self.assertAlmostEqual(b['T'],1.)
        self.assertAlmostEqual(b['R'],0.)
    def test_kerr_cusp(self):
        roots=m.kerr_roots(2.,1.9)
        self.assertEqual(len(roots),3)
        self.assertEqual(sum(x['stable'] for x in roots),2)
        self.assertGreater(m.kerr_screen()[0]['cusp_deficit'],1e12)
    def test_cascade(self):
        for r in m.cascade_demo():
            self.assertAlmostEqual(r['R'],r['expected_R'],12)
            self.assertLess(r['unitary_error'],1e-12)

    def test_quartic_step(self):
        for row in m.step_quartic():
            for step in row['series']:
                self.assertLess(step['norm_error'],1e-9)
                self.assertGreater(step['min_probability'],-1e-12)
                self.assertTrue(all(0<=x<=1 for x in step['rise_R']+step['recovery_T']))
    def test_harmonic_step(self):
        r=m.leverage(1.,1e-6,100,1,1)
        self.assertLess(r['hot_R_10ms'],r['hot_R']+1e-9)
        self.assertLessEqual(r['recovery_T_100ms'],r['cold_T']+1e-9)

if __name__=='__main__':unittest.main()
