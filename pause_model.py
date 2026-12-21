"""An alternative to the positive feedback example in transport.py.

Two idealized changes give matched steady active output, then separate when
removed. All parameters are illustrative. No observations are fitted here.
"""
from dataclasses import dataclass
from math import exp, expm1, fsum, isclose, isfinite, log
from typing import NamedTuple


class Plateau(NamedTuple):
    baseline: float
    supported: float
    local_s: float
    local_r: float


class Outflow(NamedTuple):
    s: float
    r: float


def _positive(value):
    if not (isfinite(value) and value > 0):
        raise ValueError("Expected a finite positive rate or duration.")


def _time(t):
    if not (isfinite(t) and t >= 0):
        raise ValueError("Time since withdrawal must be finite and nonnegative.")


@dataclass(frozen=True)
class PauseModel:
    """Input F, fraction c delayed, active loss rate k, matched factor a."""

    F: float = 1.0
    c: float = 0.6
    k: float = 1.0
    a: float = 2.0

    def __post_init__(self):
        _positive(self.F)
        _positive(self.k)
        if not 0 <= self.c <= 1 or not (isfinite(self.a) and self.a > 1):
            raise ValueError("Require 0 <= c <= 1 and finite a > 1.")

    def _through(self, survival):
        return self.F * ((1 - self.c) + self.c * survival)

    def plateau(self, rate=1.0):
        """Exponential dwell with baseline exit rate 'rate'.

        S divides loss by a. R multiplies exit speed by a.
        Local pools count only active cargo still waiting.
        """
        _positive(rate)
        local_s = self.F * self.c / (rate + self.k / self.a)
        return Plateau(self._through(rate / (rate + self.k)),
                       self._through(rate / (rate + self.k / self.a)),
                       local_s, local_s / self.a)

    def flux(self, t, rate=1.0):
        """Right-continuous output after removal from the matched plateaus."""
        _time(t)
        p = self.plateau(rate)
        direct = self.F * (1 - self.c)
        decay = exp(-(rate + self.k) * t)
        return Outflow(*(p.baseline + (direct + rate * b - p.baseline) * decay
                         for b in (p.local_s, p.local_r)))

    def distal(self, t, loss, rate=1.0):
        """Terminal amount N following N' = J - loss*N, exponential dwell."""
        _time(t)
        _positive(loss)
        p = self.plateau(rate)
        decay = rate + self.k
        delta = abs(loss - decay)
        # Convolution of the two exponentials, stable for nearly equal rates.
        weight = (t if delta == 0 else -expm1(-delta * t) / delta)
        weight *= exp(-min(loss, decay) * t)
        shared = (p.baseline + (p.supported - p.baseline) * exp(-loss * t)) / loss
        return Outflow(*(shared + (j - p.baseline) * weight
                         for j in self.flux(0, rate)))

    def mixture(self, t, waits):
        """Direct evaluation for (baseline work T, probability) pairs.

        The pre-withdrawal progression speed switches to 1 for *all* cargo
        at t=0. At a jump t=T return the right limit. See METHODS.md.
        """
        _time(t)
        waits = tuple(waits)
        for duration, mass in waits:
            _positive(duration)
            if not (isfinite(mass) and mass >= 0):
                raise ValueError("Invalid mass.")
        if not isclose(fsum(w for _, w in waits), 1.0, rel_tol=0, abs_tol=1e-12):
            raise ValueError("Masses must sum to 1.")
        new = fsum(w * exp(-self.k * T) for T, w in waits if T <= t)
        old = fsum(w * exp(-self.k * (t + (T - t) / self.a))
                   for T, w in waits if T > t)
        return Outflow(self._through(new + old), self._through(new + old / self.a))

    def largest_gain_wait(self):
        """Maximizer of exp(-k*T/a)-exp(-k*T) for an individual captured unit."""
        return log(self.a) / (self.k * (1 - 1 / self.a))
