"""Can a delayed protective effect spare short reversible waits a one-off cost?

The clock starts on entry to one wait, not at the start of any treatment.
Time is expressed in *hypothetical* half-lives of activity while waiting.
No fitted parameter, biological timer, or medical time scale is assumed.
"""
from math import exp, fsum, isclose, isfinite, log, sqrt

K = log(2.)
EXAMPLES = {
    "one": ((.4, 1.),),
    "mixed": ((.1, .8), (1.6, .2)),
}


def _validate(law, b, delay, *, continuous):
    pairs = tuple(law)
    if not (0. < b <= 1. and isfinite(delay) and delay >= 0.):
        raise ValueError("Expected 0 < b <= 1 and a finite nonnegative delay.")
    if not all(isfinite(x) and x > 0. and isfinite(p) and p >= 0. for x, p in pairs):
        raise ValueError("Expected positive finite waits or means, nonnegative weights.")
    if not isclose(fsum(p for x, p in pairs), 1., abs_tol=1e-12, rel_tol=0):
        raise ValueError("Weights must sum to one.")
    if continuous and any(1./x == float("inf") for x, p in pairs):
        raise ValueError("Means must have finite reciprocals.")
    return pairs


def discrete(law, b, delay):
    """Return baseline and protected active output per input.

    The effect applies only to molecules still waiting just after 'delay'.
    A molecule exiting at the boundary is unaffected. Survival up to that
    boundary is never improved retrospectively.
    """
    law = _validate(law, b, delay, continuous=False)
    baseline = fsum(p * 2.**(-x) for x, p in law)
    output = fsum(p * (2.**(-x) if x <= delay else b * 2.**(-.5*(x+delay)))
                  for x, p in law)
    return baseline, output


def exponential(law, b, delay, *, random_delay=False):
    """Mixture of (mean wait, probability), with exponential wait per class.

    Use a deterministic trigger delay, or an independent exponentially
    distributed trigger delay with that mean. Zero means immediate action.
    """
    law = _validate(law, b, delay, continuous=True)
    baseline, output = [], []
    for mean, prob in law:
        p0 = 1. / (1.+K*mean)
        p1 = 1. / (1.+K*mean/2.)
        hazard = K+1./mean
        scale = 1./(1.+hazard*delay) if random_delay else exp(-hazard*delay)
        baseline.append(prob*p0)
        output.append(prob*(p0*(1.-scale)+b*p1*scale))
    return fsum(baseline), fsum(output)


def break_even(law, *, continuous=False):
    """Common cost threshold for immediate action and two lower bounds."""
    law = _validate(law, 1., 0., continuous=continuous)
    mean = fsum(x*p for x, p in law)
    baseline, protected = (exponential if continuous else discrete)(law, 1., 0.)
    if protected == 0. or baseline == 0.:
        raise ValueError("Survival is too small for floating point comparison.")
    return dict(mean=mean, from_mean=2.**(-.5*mean),
                from_baseline=sqrt(baseline), required_retention=baseline/protected)


def comparison(b=.9, delay=.5):
    """All quantities refer to a steady supply, with no feedback."""
    rows = []
    for name, law in EXAMPLES.items():
        for kind, sim in [("fixed", discrete), ("exponential", exponential)]:
            base, now = sim(law, b, 0.)
            later = sim(law, b, delay)[1]
            values = dict(law=name, within_class=kind, wait_and_weight=law,
                          immediate_threshold=break_even(law, continuous=sim is exponential),
                          baseline=base, immediate=now, delayed=later,
                          min_influx_ratio_delayed=base/later)
            if sim is exponential:
                noisy = sim(law, b, delay, random_delay=True)[1]
                values.update(random_delay=noisy, min_influx_ratio_random=base/noisy)
            rows.append(values)
    return dict(status="Synthetic. Time unit is an assumed activity half-life during a wait.",
                retained_at_trigger=b, delay=delay, scenarios=rows)
