"""Sample size with paper-and-pencil formulas. tests/ checks them against simulation."""

from __future__ import annotations

from math import ceil, exp, log, sqrt
from statistics import NormalDist

_N = NormalDist()


def events_for_treatment_effect(hr, alpha=0.05, power=0.8, allocation=0.5):
    """Schoenfeld (1983): events needed to detect a hazard ratio, two-sided alpha."""
    z = _N.inv_cdf(1 - alpha / 2) + _N.inv_cdf(power)
    return ceil(z**2 / (allocation * (1 - allocation) * log(hr) ** 2))


def events_for_interaction(ratio_of_hr, positive_share, alpha=0.05, power=0.8, allocation=0.5):
    """Total events needed to detect that the drug effect differs between marker groups.

    ``positive_share`` is the share of *events* in marker-positive patients. With half the events
    in each group and the same size of effect, this is four times the number above.
    """
    z = _N.inv_cdf(1 - alpha / 2) + _N.inv_cdf(power)
    s = positive_share
    return ceil(z**2 / (allocation * (1 - allocation) * s * (1 - s) * log(ratio_of_hr) ** 2))


def power_from_events(hr, events, alpha=0.05, allocation=0.5):
    """Chance that a trial with this many events finds the effect (right direction only)."""
    return _N.cdf(
        abs(log(hr)) * sqrt(events * allocation * (1 - allocation)) - _N.inv_cdf(1 - alpha / 2)
    )


def event_probability(hazard, accrual, follow_up, dropout=0.0):
    """Chance that an exponential event is seen before dropout or the analysis date."""
    total = hazard + dropout
    seen = 1 - (exp(-total * follow_up) - exp(-total * (accrual + follow_up))) / (total * accrual)
    return hazard / total * seen


def positive_predictive_value(sensitivity, specificity, prevalence):
    """Among patients the test calls positive, the share that truly is."""
    true_pos = sensitivity * prevalence
    return true_pos / (true_pos + (1 - specificity) * (1 - prevalence))
