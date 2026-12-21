"""Independent balance equations, quadrature and counterexamples."""
import math
import unittest

import numpy as np
from scipy.integrate import quad, solve_ivp

from pause_model import PauseModel
from revisit import matched_example


class TestPauseModel(unittest.TestCase):
    def test_reference_and_input_penalty(self):
        p = PauseModel().plateau()
        np.testing.assert_allclose(p, [.7, .8, .4, .2])
        np.testing.assert_allclose(PauseModel().flux(0), [.8, .6])
        self.assertAlmostEqual(.875 * p.supported, p.baseline)
        self.assertLess(.85 * p.supported, p.baseline)

    def test_distal_against_independent_pool_ode(self):
        for m, r in ((PauseModel(), 1), (PauseModel(2.3, .85, 1.2, 3.1), .67)):
            for d in (.5*m.k, m.k, r+m.k, r+m.k+1e-11, 3*m.k):
                times = np.linspace(0, 7, 49)
                for i, (progress, loss) in enumerate(((1, m.k/m.a), (m.a, m.k))):
                    b0 = m.F*m.c / (progress*r + loss)
                    n0 = (m.F*(1-m.c) + progress*r*b0) / d

                    def rhs(t, state):
                        b, n = state
                        return [m.F*m.c - (r+m.k)*b, m.F*(1-m.c) + r*b - d*n]

                    sol = solve_ivp(rhs, (0, 7), [b0, n0], t_eval=times, method="DOP853",
                                    rtol=1e-11, atol=1e-13)
                    self.assertTrue(sol.success)
                    expected = [m.distal(t, d, r)[i] for t in times]
                    np.testing.assert_allclose(sol.y[1], expected, rtol=1e-10, atol=1e-11)

    def test_finite_window_identity(self):
        for model in (PauseModel(), PauseModel(2, .75, .3, 4)):
            for waits in ([(1, 1)], [(.25, .75), (3.25, .25)], matched_example()):
                for lo, hi in ((0, .2), (.1, 1.5), (0, 4)):
                    def difference(t):
                        s, r = model.mixture(t, waits)
                        self.assertGreaterEqual(s, r)
                        return s - r

                    area = quad(difference, lo, hi, points=[t for t, _ in waits])[0]
                    drop = model.mixture(lo, waits).s - model.mixture(hi, waits).s
                    self.assertAlmostEqual(model.k * area, drop, places=11)

    def test_distal_identity_and_sign(self):
        m = PauseModel()
        for d in (.5, 1., 2., 3.):
            area = quad(lambda t: m.distal(t, d).s - m.distal(t, d).r, .1, 2.)[0]
            self.assertAlmostEqual(m.k*area, m.distal(.1, d).s-m.distal(2, d).s)
        self.assertAlmostEqual(m.distal(.5, 2).r, .35)
        self.assertGreater(m.distal(1, 1).r, .7)
        self.assertLess(m.distal(1, 2).r, .35)

    def test_same_plateaus_can_hide_opposite_intermediate_signs(self):
        waits = matched_example()
        m = PauseModel()
        self.assertAlmostEqual(sum(t*w for t, w in waits), 1)
        np.testing.assert_allclose(m.mixture(0, waits), m.flux(0))
        np.testing.assert_allclose(m.mixture(3, waits), [.7, .7])
        self.assertLess(m.flux(.6).r, .7)
        self.assertGreater(m.mixture(.6, waits).r, .7)

    def test_peak_wait(self):
        m = PauseModel()
        self.assertAlmostEqual(m.largest_gain_wait(), 2 * math.log(2))
        t = np.linspace(0, 15, 100001)
        self.assertAlmostEqual(float(max(np.exp(-t/2)-np.exp(-t))), .25, places=8)

    def test_continuous_dwell_against_mixture_formula(self):
        # Split at the moving boundary, then integrate over the exponential
        # work density. The analytical formula instead solves a pool ODE.
        m = PauseModel(1.8, .72, 1.45, 3.)
        rate = .8
        for t in (0, .23, 1.4, 6.):
            for i in (0, 1):
                def integrand(T):
                    return m.mixture(t, [(T, 1)])[i] * rate * math.exp(-rate*T)

                before = quad(integrand, 0, t)[0] if t else 0.
                after = quad(integrand, t, np.inf)[0]
                self.assertAlmostEqual(before + after, m.flux(t, rate)[i], places=10)

    def test_deterministic_long_wait_can_start_above_baseline(self):
        m = PauseModel()
        waits = [(4, 1.)]
        self.assertGreater(m.mixture(0, waits).r, m.mixture(4, waits).r)
        self.assertLess(m.mixture(3.9, waits).r, m.mixture(4, waits).r)
        self.assertAlmostEqual(m.mixture(4, waits).r, m.mixture(4, waits).s)

    def test_input_domains(self):
        for args in (dict(c=1.5), dict(k=0), dict(a=1), dict(F=math.nan)):
            with self.assertRaises(ValueError):
                PauseModel(**args)
        m = PauseModel()
        for waits in ([], [(0, 1)], [(1, .9)], [(1, 1.1), (2, -.1)]):
            with self.assertRaises(ValueError):
                m.mixture(0, waits)
        with self.assertRaises(ValueError):
            m.distal(0, 0)
        with self.assertRaises(ValueError):
            m.flux(-1)
        np.testing.assert_allclose(PauseModel(c=0).flux(1), [1, 1])
