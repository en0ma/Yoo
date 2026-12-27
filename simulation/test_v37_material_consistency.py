import math
import unittest
import numpy as np
import v37_material_consistency as v

class ConsistencyTests(unittest.TestCase):
    def test_detailed_balance(self):
        temp=358.15
        gap=.4
        ratio=100*np.exp(-gap/(v.v36.KB_EV*temp))
        self.assertAlmostEqual(v.detailed_back(1e9,gap,temp,100)/1e9,ratio)
        with self.assertRaises(ValueError):
            v.detailed_back(1.,gap,temp,0.)
    def test_pole_loss(self):
        p,m=v.poles(1.,2.,.1,.0001,.0001)
        self.assertAlmostEqual(-2*p.imag,.0001)
        self.assertAlmostEqual(-2*m.imag,.0001)
        self.assertLess(p.real,1.)
        p,m=v.poles(1.,2.,.1,1e-5,.002)
        self.assertGreaterEqual(-2*p.imag,0.)
        self.assertAlmostEqual(-2*(p+m).imag,.00201)
    def test_lorentz_bound(self):
        self.assertEqual(v.lorentz_absorption_bound(0.,.1),1.)
        self.assertAlmostEqual(v.lorentz_absorption_bound(.05,.1),.5)
        self.assertLess(v.lorentz_absorption_bound(1.,1e-8),1e-16)
    def test_ou_small_time(self):
        t,tau,sigma=1e-15,1e-8,1e-6
        self.assertAlmostEqual(v.ou_exponent(t,sigma,tau)/(sigma*t/v.HB_EV)**2,.5,places=6)
    def test_ou_coherence_width(self):
        w=np.array([1e-8,1e-9])
        np.testing.assert_allclose(v.coherence_width(w,0.,1e-9),w)
        self.assertTrue(np.all(v.coherence_width(w,1e-7,1e-9)>w))
        t=2*v.HB_EV/v.coherence_width(w,1e-7,1e-9)
        np.testing.assert_allclose(w*t/(2*v.HB_EV)+v.ou_exponent(t,1e-7,1e-9),1.)
    def test_kernel(self):
        self.assertAlmostEqual(v.kernel(0.).real,.49)
        self.assertLess(v.angular_ratio(),v.LIMIT)
        self.assertGreater(v.angular_ratio(2*np.pi*100,1e-3),v.LIMIT)
    def test_saha(self):
        total,mu,binding=.8,.001,.0544
        frac=v.saha_bound_fraction(total,mu,binding)
        K=mu*v.v36.ME*v.v36.KB*358.15/(2*np.pi*v.v36.HB**2)*1e-12*math.exp(-binding/(v.v36.KB_EV*358.15))
        self.assertAlmostEqual(total*(1-frac)**2/frac,K)
        self.assertLess(v.saha_bound_fraction(.01,mu,binding),frac)
        self.assertEqual(v.saha_bound_fraction(0.,mu,binding),0.)
    def test_exchange(self):
        r=dict(bare_mass=.01,offset_eV=1.,detuning_eV=1.)
        m=v.exchange_matches(r,.0003,.005)
        self.assertEqual(len(m),1)
        self.assertEqual(m[0]['dielectric'],1.)
        self.assertAlmostEqual(m[0]['U'],.00045719784979868314)

if __name__=='__main__':
    unittest.main()
