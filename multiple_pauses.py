"""Matched mechanisms on routes with several reversible pauses and fixed runs."""
from dataclasses import dataclass
from math import exp, expm1, isfinite

from pause_model import Outflow


@dataclass(frozen=True)
class Stage:
    """A wait followed by unchanged travel, in order from source to outlet."""

    wait: float
    loss: float
    factor: float
    run_after: float = 0.

    def __post_init__(self):
        vals = (self.wait, self.loss, self.factor, self.run_after)
        if (not all(map(isfinite, vals)) or self.wait <= 0 or self.loss <= 0
                or self.factor <= 1 or self.run_after < 0):
            raise ValueError("Require positive wait and loss, factor > 1, run >= 0.")


class Route:
    """One path. Identical pre-withdrawal outflows under S and R.

    Constant losses in unchanged runs can be absorbed into the input weight.
    Summing multiple routes at fixed weights permits arbitrary correlations
    between the stages of a route. See METHODS.md section 10.
    """

    def __init__(self, stages, weight=1.):
        if not isfinite(weight) or weight < 0:
            raise ValueError("Expected a finite, nonnegative input weight.")
        self.weight = weight
        self.stages = tuple(stages)
        self.supported = weight * exp(-sum(s.loss * s.wait / s.factor for s in self.stages))
        self.baseline = weight * exp(-sum(s.loss * s.wait for s in self.stages))
        timeline = []
        offset = 0.
        for s in reversed(self.stages):
            offset += s.run_after
            timeline.append((offset, offset + s.wait, s))
            offset += s.wait
        self.windows = tuple(timeline)

    def flux(self, t):
        """Right limits at the edges. Outside a wait window S and R agree."""
        if not isfinite(t) or t < 0:
            raise ValueError("Require finite t >= 0.")
        extra = 0.
        factor = 1.
        for start, end, stage in self.windows:
            elapsed = min(stage.wait, max(0., t - start))
            extra += stage.loss * (1 - 1/stage.factor) * elapsed
            if start <= t < end:
                factor = stage.factor
        s = self.supported * exp(-extra)
        return Outflow(s, s / factor)

    def gap_area(self, left, right):
        """Integral of S minus R over [left, right], without a time grid."""
        if not (0 <= left <= right and isfinite(right)):
            raise ValueError("Invalid window.")
        area = 0.
        start_flux = self.supported
        for start, end, stage in self.windows:
            rate = stage.loss * (1 - 1/stage.factor)
            lo, hi = max(left, start), min(right, end)
            if hi > lo:
                flow = start_flux * exp(-rate * (lo - start))
                area += flow * (-expm1(-rate * (hi - lo))) / stage.loss
            start_flux *= exp(-rate * stage.wait)
        return area


def two_stops():
    """An illustration only. The two loss rates differ by a factor of four."""
    return Route([Stage(1., .5, 2., .75), Stage(.5, 2., 2., .25)])
