import unittest
import math
import numpy as np
import v40_multimode_force as v

class V40(unittest.TestCase):
    geom=(160e-6,30e-6,.02,.5,0.,0.)
    def test_passes(self):
        self.assertEqual(v.effective_passes(100,0),100)
        self.assertAlmostEqual(v.effective_passes(100,.01),sum(.99**i for i in range(100)))
    def test_conservation(self):
        mom=v.moments(*self.geom)
        a=v.optical(1e-7,2e-18,4*np.pi/v.WL,.03,.98,mom)
        np.testing.assert_allclose(a['total_R']+a['total_T']+a['aux'],1,atol=1e-14)
        self.assertTrue(np.all(a['R']<=a['total_R']+1e-14))
    def test_same_mode(self):
        mom=v.moments(160e-6,30e-6,.02,0.,0.,0.)
        a=v.optical(1e-7,2e-18,4*np.pi/v.WL,.03,.98,mom)
        self.assertTrue(np.all(a['R']+a['T']<=1+1e-14))
    def test_scaling(self):
        a=v.case(self.geom,1,1e-6,100,1,.01,0.)
        b=v.case(self.geom,10000,1e-6,100,1,.01,0.)
        self.assertAlmostEqual(a['t90_s'],b['t90_s'])
        self.assertAlmostEqual(a['thermal_rms_358_m']/b['thermal_rms_358_m'],100)
        self.assertAlmostEqual(b['force_hot_N']/a['force_hot_N'],10000)
    def test_transient_minimum(self):
        mom=v.moments(*self.geom);slope=4*np.pi/v.WL
        lo,hi=1e-8,1.27e-7;var=2e-18
        a=v.minimum_transmission(lo,hi,var,slope,.01,.99,mom[1],mom[3])
        b=np.min([v.optical(q,var,slope,.01,.99,mom)['T'] for q in np.linspace(lo,hi,501)],axis=0)
        self.assertTrue(np.all(a<=b+1e-14))
        np.testing.assert_allclose(a,b,atol=1e-6)
    def test_film(self):
        r=v.membrane_reflectance(100e-9)
        self.assertTrue(np.all(r>=0))
        self.assertLessEqual(r.max(),.36+1e-12)
        a=v.case(self.geom,10000,3.1e-4,10000,1,.01,0.,film_nm=100)
        self.assertLess(a['effective_encounters'],.563)
        self.assertFalse(a['all_T_pass'])
    def test_loss(self):
        a=v.case(self.geom,10000,1e-6,10000,100,.01,0.)
        b=v.case(self.geom,10000,1e-6,10000,100,.01,1e-4)
        self.assertLess(b['force_hot_N'],a['force_hot_N'])
        self.assertLess(b['readout_through'],a['readout_through'])
if __name__=='__main__': unittest.main()
