"""General mixed-principal-part checks, independent of assignment data."""
import unittest
import numpy as np
from pde_methods import calculate, principal_amplification
from test_pde import time

class HyperbolicTests(unittest.TestCase):
    def problem(self,**kw):
        # Manufactured u=x^2+t^2+3*x*t: utt=2, uxx=2, uxt=3.
        p=time(mode='Hyperbolic 1D',m='1',d='0',a='-2',mixed='4',
               source='-6',ic='x^2',velocity='3*x',stability='Warn and run',
               time_left_gamma='x^2+t^2+3*x*t',time_right_gamma='x^2+t^2+3*x*t')
        p.update(kw);return p

    def test_negative_a_manufactured_all_weights(self):
        for method,theta in [('Explicit','1'),('Weighted implicit','.5'),('Weighted implicit','0')]:
            r=calculate(self.problem(time_method=method,theta=theta))
            g=r['pde_grid'];x=np.array(g['x'])[None,:];t=np.array(g['t'])[:,None]
            np.testing.assert_allclose(g['u'],x*x+t*t+3*x*t,atol=1e-11)
            self.assertTrue(any('amplification' in w for w in r['warnings']))
            self.assertTrue(any(z['title']=='Hyperbolic characteristics' for z in r['tables']))

    def test_nonhyperbolic_and_nonpositive_mass_rejected(self):
        for change in [dict(mixed='1'),dict(m='0'),dict(m='-1')]:
            with self.assertRaises(ValueError):calculate(self.problem(**change))

    def test_default_rejects_endpoint_mismatch(self):
        with self.assertRaisesRegex(ValueError,'characteristic counts'):
            calculate(self.problem(stability='Reject unsafe'))

    def test_variable_coefficients_manufactured(self):
        r=calculate(self.problem(m='1+x/5',a='-1-x/10',mixed='4+t',
                    source='2*(1+x/5)-2*(-1-x/10)-3*(4+t)'))
        g=r['pde_grid'];x=np.array(g['x'])[None,:];t=np.array(g['t'])[:,None]
        np.testing.assert_allclose(g['u'],x*x+t*t+3*x*t,atol=1e-11)

    def test_principal_roots_at_nyquist(self):
        # For m=1,a=-1,r=1,theta=1, polynomial at pi: z^2-6z+1.
        amp,_=principal_amplification(1,-1,3,1,1)
        self.assertGreaterEqual(amp,3+np.sqrt(8)-1e-10)
        # Ordinary explicit wave below CFL=1 has unit-modulus roots.
        amp,_=principal_amplification(1,1,0,.5,1)
        self.assertAlmostEqual(amp,1,places=10)

    def test_velocity_compatibility_strict_and_reported(self):
        p=self.problem(ic='0',velocity='1',source='0',time_left_gamma='0',time_right_gamma='0')
        r=calculate(p)
        row=next(z for z in r['tables'] if z['title']=='Initial velocity boundary compatibility')
        self.assertEqual(row['rows'],[['left',1.0],['right',1.0]])
        p['compatibility']='Require compatibility'
        with self.assertRaisesRegex(ValueError,'Initial velocity'):calculate(p)

    def test_old_wave_sessions_still_supported(self):
        old=calculate(time(mode='Wave',d='0',dt='.025',source='0',velocity='0',
                          time_left_gamma='x^2+t^2',time_right_gamma='x^2+t^2'))
        g=old['pde_grid'];x=np.array(g['x'])[None,:];t=np.array(g['t'])[:,None]
        np.testing.assert_allclose(g['u'],x*x+t*t,atol=1e-12)

if __name__=='__main__':unittest.main()
