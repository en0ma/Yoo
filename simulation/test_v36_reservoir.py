import math
import unittest
import numpy as np
from v36_reservoir import (
    exchange, thermal_exchange_bound, indirect_hartree, indirect_bound,
    allocation_window, step_unsettled, KB_EV, RY,
)

class BoundsTests(unittest.TestCase):
    def test_exchange_screening_cancels(self):
        for eps in (1.,2.,4.,16.):
            self.assertAlmostEqual(exchange(.001,eps,12.)[2],.00045719784979868314,places=15)
    def test_thermal_bound_tight_at_threshold(self):
        for eps in (1.,2.,4.):
            mu=KB_EV*358.15*eps**2/(4*RY)
            self.assertAlmostEqual(exchange(mu,eps,12.)[2],thermal_exchange_bound(eps),places=15)
    def test_direct_fourier_limit(self):
        d,u=indirect_bound()
        self.assertAlmostEqual(d,46.65669325594385)
        self.assertAlmostEqual(u,.0008442588448835896)
        self.assertAlmostEqual(indirect_hartree(d,1.,1e-12),u,places=12)
        self.assertLess(indirect_hartree(d,1.,.1),u)
        self.assertEqual(indirect_hartree(0.,1.,0.),0.)
    def test_inverse_allocation_conserves_power(self):
        lo=np.broadcast_to(np.array([1.,2.])[None,:,None],(3,2,4))
        hi=lo*2
        low,high,ok,l,u=allocation_window(lo,hi)
        self.assertTrue(ok)
        self.assertEqual((low,high),(3.,6.))
        w=l/low
        self.assertAlmostEqual(w.sum(),1.)
        self.assertTrue(np.all(low*w>=l))
        self.assertTrue(np.all(low*w<=u))
    def test_incompatible_band(self):
        lo=np.array([[[2.,3.],[1.,2.]]])
        hi=np.array([[[2.5,4.],[3.,3.]]])
        self.assertFalse(allocation_window(lo,hi)[2])
    def test_step_equal_poles(self):
        self.assertAlmostEqual(float(step_unsettled(2.,2.,.5)),2/math.e)
        self.assertEqual(float(step_unsettled(2.,3.,0.)),1.)
        self.assertLess(float(step_unsettled(2.,3.,5.)),.001)
    def test_same_band_does_not_duplicate_power(self):
        lo=np.ones((3,5,16))
        hi=2*lo
        a,b,ok,*_=allocation_window(lo,hi)
        self.assertTrue(ok)
        self.assertEqual((a,b),(5.,10.))

if __name__=='__main__':
    unittest.main()
