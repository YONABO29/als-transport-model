"""Dimensionless axonal transport thought experiment. No patient data or clinical outputs."""

from math import exp, isclose

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

M = 0.10
BEFORE, AFTER = 0.45, 0.30
# Each case starts at the pre-recovery equilibrium. All end with a=1 and c=AFTER.
CASES = {
    "concurrent_1": (1.0, AFTER),
    "concurrent_0_8": (0.8, AFTER),
    "prior_1": (1.0, BEFORE),
    "no_support": (0.0, AFTER),
}


def speed_bound(q):
    """Return the initial arrival fraction maximizing p**q-p, and its gain."""
    if not 0 < q < 1:
        raise ValueError("The transit-time ratio must lie in (0, 1).")
    p = q ** (1 / (1 - q))
    return p, p**q - p


def arrival(x, c=AFTER, r=0.05, a=1.0):
    """Active fraction delivered. Use the right-hand limit at zero."""
    sensitive = exp(-c / (a * x)) if x > 0 else 0.0
    return exp(-M / a) * (r + (1 - r) * sensitive)


def equilibria(c=AFTER, r=0.05):
    """Find steady states without support by splitting the interval at turning points."""
    if not 0 < r < 1 or not 0 < c < 1:
        raise ValueError("This solver assumes r and c in (0, 1).")

    def flow(x):
        return arrival(x, c, r) - x

    def slope(x):
        if x == 0:
            return -1.0
        return exp(-M - c / x) * (1 - r) * c / x**2 - 1

    # dP/dx peaks at c/2. Each resulting bracket contains at most one root.
    cuts = [0.0, 1.0]
    if slope(c / 2) > 0:
        cuts[1:1] = [brentq(slope, 0, c / 2), brentq(slope, c / 2, 1)]
    roots = [x for x in cuts[1:-1] if isclose(flow(x), 0.0, abs_tol=1e-14)]
    for left, right in zip(cuts, cuts[1:]):
        if left not in roots and right not in roots and flow(left) * flow(right) < 0:
            roots.append(brentq(flow, left, right, xtol=1e-14))
    return sorted(roots)


def simulate(case, times, r=0.05, lag=0.0):
    """Sample x at increasing dimensionless times after temporary support ends."""
    times = np.asarray(times, dtype=float)
    if not lag >= 0 or not np.isfinite(lag):
        raise ValueError("Lag must be finite and nonnegative.")
    if (times.ndim != 1 or not times.size or times[0] < 0 or times[-1] <= 0
            or not np.isfinite(times).all() or np.any(np.diff(times) <= 0)):
        raise ValueError("Expected increasing, nonnegative times ending after zero.")
    duration, c_pulse = CASES[case]
    initial = equilibria(BEFORE, r)[0]
    state = [initial, initial] if lag else [initial]

    def evolve(y0, end, c, a, samples=None):
        def rhs(_, y):
            p = arrival(y[0], c, r, a)
            if lag:
                return [y[1] - y[0], (p - y[1]) / lag]
            return [p - y[0]]

        result = solve_ivp(rhs, (0, end), y0, t_eval=samples,
                           method="LSODA" if lag else "DOP853",
                           rtol=1e-11, atol=1e-13)
        if not result.success:
            raise RuntimeError(result.message)
        return result.y

    if duration:
        state = evolve(state, duration, c_pulse, 2.0)[:, -1]
    return evolve(state, times[-1], AFTER, 1.0, times)[0]
