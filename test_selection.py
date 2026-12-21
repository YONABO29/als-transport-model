"""Check the steady-state selection comparison using other constructions."""
import math
import unittest

import numpy as np
from scipy.integrate import quad

from selection import EXAMPLES, K, break_even, comparison, discrete, exponential


class TestSelection(unittest.TestCase):
    def test_table_and_boundary(self):
        one, mixed = EXAMPLES.values()
        base, now = discrete(one, .9, 0.)
        self.assertAlmostEqual(now-base, .0256372237113)
        # A departure at the threshold incurs no cost.
        self.assertEqual(discrete(one, .9, .4), (base, base))
        base, now = discrete(mixed, .9, 0.)
        self.assertAlmostEqual(now-base, -.0135447799925)
        self.assertAlmostEqual(discrete(mixed, .9, .5)[1]-base, .0209588740646)
        row = comparison()["scenarios"][-1]
        self.assertAlmostEqual(row["random_delay"]-row["baseline"], .00440004808041)
        self.assertAlmostEqual(row["min_influx_ratio_random"], .9948074236672)
        self.assertLess(.994 * row["random_delay"], row["baseline"])

    def test_bounds_and_same_sign_for_one_exponential(self):
        rng = np.random.default_rng(732)
        for _ in range(70):
            law = list(zip(rng.uniform(.002, 8, 7), rng.dirichlet(np.ones(7))))
            for fun in (discrete, exponential):
                t = break_even(law, continuous=fun is exponential)
                self.assertLessEqual(t["from_mean"], t["from_baseline"] + 1.e-14)
                self.assertLessEqual(t["from_baseline"], t["required_retention"] + 1.e-14)
                pre, on = fun(law, t["required_retention"], 0.)
                self.assertAlmostEqual(pre, on, places=13)
        for mean in (.1, .4, 3.):
            law = [(mean, 1.)]
            for b in (.4, .9, 1.):
                base, start = exponential(law, b, 0.)
                for noisy in (False, True):
                    for u in (.05, .2, .5):
                        after = exponential(law, b, u, random_delay=noisy)[1]
                        self.assertGreater((after-base)*(start-base), 0.)
                        self.assertLessEqual(abs(after-base), abs(start-base))

    def test_continuous_wait_against_direct_integration(self):
        for b, t in [(.9, .5), (1., .2), (.4, 1.), (.9, 0.)]:
            law = EXAMPLES["mixed"]
            # Integrate over realized exit times. Split at the trigger.
            expected = 0.
            for mean, p in law:
                def density(h):
                    return math.exp(-h/mean) / mean
                before = quad(lambda h: density(h)*2**(-h), 0., t, epsabs=1e-12)[0]
                after = quad(lambda h: density(h)*b*2**(-.5*(h+t)), t, np.inf, epsabs=1e-12)[0]
                expected += p*(before+after)
            self.assertAlmostEqual(expected, exponential(law, b, t)[1], places=10)

    def test_noisy_trigger_against_independent_pool_balance(self):
        # Before triggering, each class has independent rates of exit, loss and
        # switching. Only b of the switched amount stays deliverable. Activated
        # material has the same exit rate and half the activity loss rate.
        law = EXAMPLES["mixed"]
        for u in (.02, .5, 2., 10.):
            for b in (.4, .9, 1.):
                total = 0.
                for mean, p in law:
                    r, trigger = 1./mean, 1./u
                    matrix = np.array([[r+K+trigger, 0.], [-b*trigger, r+K/2.]])
                    pools = np.linalg.solve(matrix, [p, 0.])
                    total += r*pools.sum()
                self.assertAlmostEqual(total, exponential(law, b, u, random_delay=True)[1])

    def test_no_penalty_prefers_immediate_action_and_invalid_inputs(self):
        for fun in (discrete, exponential):
            base, start = fun(EXAMPLES["mixed"], 1., 0.)
            for t in (.05, .2, .5, 1., 3.):
                later = fun(EXAMPLES["mixed"], 1., t)[1]
                self.assertGreaterEqual(later, base)
                self.assertLessEqual(later, start)
            for law in ([], [(1, .99)], [(0, 1)], [(1, 2), (2, -1)], [(math.nan, 1)]):
                with self.assertRaises(ValueError):
                    fun(law, .9, .2)
            for b, delay in ((.9, -.1), (0., 1.), (1.1, 0.), (.5, math.inf)):
                with self.assertRaises(ValueError):
                    fun([(1., 1.)], b, delay)
