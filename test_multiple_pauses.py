"""Cross-check a fixed-route formula using forward travel of individual cohorts."""
import math
import unittest

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from multiple_pauses import Route, Stage, two_stops
from pause_model import PauseModel


def travel(route, entry, mechanism):
    """Independently follow one unit of work forward through the switch at 0."""
    now, loss = entry, 0.
    for stage in route.stages:
        speed = stage.factor if mechanism == "R" else 1.
        hazard = stage.loss / stage.factor if mechanism == "S" else stage.loss
        earlier = min(stage.wait/speed, max(-now, 0.))
        later = max(stage.wait - earlier*speed, 0.)
        loss += hazard*earlier + stage.loss*later
        now += earlier + later + stage.run_after
    return now, math.exp(-loss)


def forward_output(route, t, mechanism, eps=1.e-5):
    # Outgoing active flux equals surviving input per time times the ratio
    # of the entrance interval to the exit interval of a narrow cohort.
    def entered(exit_time):
        return brentq(lambda t0: travel(route, t0, mechanism)[0] - exit_time,
                      exit_time - sum(s.wait+s.run_after for s in route.stages)-1, exit_time)
    width = entered(t+eps) - entered(t-eps)
    return route.weight * travel(route, entered(t), mechanism)[1] * width / (2*eps)


class TestRoutes(unittest.TestCase):
    def test_delayed_difference_can_return(self):
        r = two_stops()
        for t in (0., .75, 1., 2.5, 3.):
            self.assertEqual(r.flux(t).s, r.flux(t).r)
        for t in (.25, .5, 1.5, 2.):
            self.assertAlmostEqual(r.flux(t).s, 2*r.flux(t).r)
        for start, end, expected in [(0, 1, 2.), (1, 3, .5), (0, 3, 1.13454215615)]:
            drop = r.flux(start).s-r.flux(end).s
            self.assertAlmostEqual(drop/r.gap_area(start, end), expected, places=9)

    def test_forward_time_of_flight(self):
        rng = np.random.default_rng(509)
        for _ in range(18):
            stages = [Stage(*params) for params in rng.uniform(
                [.1, .05, 1.01, .03], [1.4, 1.6, 4., 1.], size=(5, 4))]
            r = Route(stages, 1.7)
            for start, end, stage in r.windows:
                for t in (start-stage.run_after/2, (start+end)/2):
                    expected = [forward_output(r, t, i) for i in ("S", "R")]
                    np.testing.assert_allclose(r.flux(t), expected, atol=1e-8, rtol=1e-8)

    def test_common_loss_identity_and_mixed_rate_bounds(self):
        rng = np.random.default_rng(335)
        for uniform in [True, False]:
            routes = []
            for _ in range(5):
                stages = [Stage(rng.uniform(.03, 1.), .75 if uniform else rng.uniform(.3, 2.),
                                rng.uniform(1.1, 3.), rng.uniform(0., .8)) for _ in range(4)]
                routes.append(Route(stages, rng.uniform(.1, 1.)))
            rates = [s.loss for r in routes for s in r.stages]
            for left, right in rng.uniform(0, 6, (8, 2)):
                a, b = sorted((left, right))
                area = sum(r.gap_area(a, b) for r in routes)
                drop = sum(r.flux(a).s - r.flux(b).s for r in routes)
                self.assertGreaterEqual(drop+1.e-12, min(rates)*area)
                self.assertLessEqual(drop-1.e-12, max(rates)*area)
                for r in routes:
                    points = [p for i, j, _ in r.windows for p in (i, j)]
                    check = quad(lambda t: r.flux(t).s-r.flux(t).r, a, b, points=points)[0]
                    self.assertAlmostEqual(r.gap_area(a, b), check, places=11)

    def test_zero_and_one_stop(self):
        direct = Route([], .4)
        r = Route([Stage(1.2, 1., 2.)], .6)
        for t in (0, .5, 1.2, 2.):
            both = np.add(r.flux(t), direct.flux(t))
            np.testing.assert_allclose(both, PauseModel().mixture(t, [(1.2, 1)]))
        for bad in ((0, 1, 2), (1, 0, 2), (1, 1, 1), (1, 1, 2, -.1)):
            with self.assertRaises(ValueError):
                Stage(*bad)
        with self.assertRaises(ValueError):
            r.gap_area(3, 1)
