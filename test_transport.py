"""Regression checks for the examples and independent RK4 integration."""

import math
import unittest

import numpy as np

from transport import AFTER, BEFORE, CASES, arrival, equilibria, simulate, speed_bound


def rk4(x, duration, c, a, step=0.001):
    def f(value):
        return arrival(value, c=c, a=a) - value

    for _ in range(round(duration / step)):
        k1 = f(x)
        k2 = f(x + step * k1 / 2)
        k3 = f(x + step * k2 / 2)
        k4 = f(x + step * k3)
        x += step * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    return x


class TestExamples(unittest.TestCase):
    def test_maximum_gain(self):
        grid = np.linspace(0, 1, 100_001)
        for q, gain in [(0.8, 0.08192), (0.9, 0.0387420489)]:
            p, bound = speed_bound(q)
            self.assertAlmostEqual(bound, gain, places=11)
            self.assertAlmostEqual((grid**q - grid).max(), bound, places=9)
            self.assertAlmostEqual(q * p**(q-1), 1.0)

    def test_equilibria(self):
        np.testing.assert_allclose(equilibria(BEFORE), [0.045283417], atol=1e-9)
        roots = equilibria()
        np.testing.assert_allclose(roots, [0.04662124, 0.12851854, 0.53681452], atol=1e-8)
        for x, stable in zip(roots, [True, False, True]):
            self.assertAlmostEqual(arrival(x), x, places=11)
            slope = (arrival(x + 1e-6) - arrival(x - 1e-6)) / 2e-6
            self.assertEqual(slope < 1, stable)

    def test_withdrawal_against_rk4(self):
        low, _, high = equilibria()
        start = equilibria(BEFORE)[0]
        for case, (duration, c) in CASES.items():
            with self.subTest(case=case):
                pulse_end = rk4(start, duration, c, 2)
                final = rk4(pulse_end, 60, AFTER, 1)
                np.testing.assert_allclose(simulate(case, [0, 60]), [pulse_end, final],
                                           atol=1e-9, rtol=0)
                self.assertAlmostEqual(final, high if case == "concurrent_1" else low)

    def test_independent_route(self):
        np.testing.assert_allclose(equilibria(r=0.07), [0.55203442], atol=1e-8)
        for case in ("concurrent_1", "no_support"):
            self.assertAlmostEqual(simulate(case, [60], r=0.07)[0], 0.55203442)

    def test_response_lag(self):
        self.assertAlmostEqual(simulate("concurrent_1", [180], lag=0.1)[0], equilibria()[0])

    def test_model_satisfies_conditional_bound(self):
        for x in np.linspace(0.001, 1, 501):
            p = arrival(x)
            slope = (arrival(x + 1e-6) - arrival(x - 1e-6)) / 2e-6
            self.assertLessEqual(x * slope, -p * math.log(p) + 1e-9)

    def test_invalid_inputs(self):
        for q in (-1, 0, 1, 1.1):
            with self.assertRaises(ValueError):
                speed_bound(q)
        with self.assertRaises(ValueError):
            simulate("prior_1", [0, 1, 0.9])
        with self.assertRaises(ValueError):
            simulate("prior_1", [0, 1], lag=-0.1)


if __name__ == "__main__":
    unittest.main()
