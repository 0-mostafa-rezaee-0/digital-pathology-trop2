"""Choosing a cut-off, and checking honestly what the choice is worth.

``choose_cutoff`` follows the published search rule: over candidate quantiles and cut-offs that
call 20% to 80% of patients positive, keep the one with the smallest Wald p-value for the
treatment-by-marker interaction in a Cox model. The published model also adjusted for smoking,
performance status and earlier lines of therapy; the simulated patients have no such factors.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .survival import interaction_fit, interaction_scan, two_sided_p


@dataclass
class Choice:
    quantile_index: int
    cutoff: float
    z: float  # Wald z of the interaction; negative means the drug works better in positives
    p: float
    beta: np.ndarray
    se: np.ndarray


def candidate_cutoffs(score, low=0.2, high=0.8, weight=None):
    """Observed score values that call between ``low`` and ``high`` of patients positive."""
    values = np.unique(score)
    w = np.ones(len(score)) if weight is None else np.asarray(weight, float)
    share = (w[:, None] * (np.asarray(score)[:, None] <= values)).sum(axis=0) / w.sum()
    return values[(share >= low - 1e-12) & (share <= high + 1e-12)]


def scan_cutoffs(score, treated, time, event, weight=None, low=0.2, high=0.8):
    """Interaction z for every candidate cut-off of one score."""
    cuts = candidate_cutoffs(score, low, high, weight)
    if len(cuts) == 0:
        return cuts, np.empty((0, 3)), np.empty((0, 3))
    positive = np.asarray(score)[:, None] <= cuts
    beta, se = interaction_scan(time, event, treated, positive, weight)
    return cuts, beta, se


def choose_cutoff(scores, treated, time, event, weight=None):
    """Smallest interaction p over all quantiles (columns of ``scores``) and cut-offs."""
    scores = np.asarray(scores, float)
    scores = scores[:, None] if scores.ndim == 1 else scores
    best = None
    for q in range(scores.shape[1]):
        cuts, beta, se = scan_cutoffs(scores[:, q], treated, time, event, weight)
        z = np.abs(beta[:, 2] / se[:, 2]) if len(cuts) else np.array([])
        if not len(z) or np.all(np.isnan(z)):
            continue
        j = int(np.nanargmax(z))
        if best is None or z[j] > abs(best.z):
            zj = float(beta[j, 2] / se[j, 2])
            best = Choice(q, float(cuts[j]), zj, two_sided_p(zj), beta[j], se[j])
    if best is None:
        raise ValueError("no cut-off could be tested on this cohort")
    return best


def evaluate_cutoff(score, cutoff, treated, time, event):
    """Everything a reader wants to know about one locked cut-off on one cohort."""
    positive = np.asarray(score) <= cutoff
    fit = interaction_fit(time, event, treated, positive)
    b, c = fit.beta, fit.cov
    # Drug effect in positives is b0 + b2; its variance needs the covariance.
    pos, pos_se = b[0] + b[2], np.sqrt(c[0, 0] + c[2, 2] + 2 * c[0, 2])
    return {
        "prevalence": float(positive.mean()),
        "hr_positive": float(np.exp(pos)),
        "hr_positive_low": float(np.exp(pos - 1.959964 * pos_se)),
        "hr_positive_high": float(np.exp(pos + 1.959964 * pos_se)),
        "hr_negative": float(np.exp(b[0])),
        "hr_marker_control": float(np.exp(b[1])),
        "ratio_of_hr": float(np.exp(b[2])),
        "z": float(b[2] / fit.se[2]),
        "p_interaction": fit.p(2),
    }


def adjusted_p(rng, scores, treated, time, event, permutations=199):
    """p-value that pays for the search.

    Shuffle which patient has which score, within each arm, repeat the *whole* search each time,
    and ask how often chance does at least as well. The null hypothesis is "the marker is
    unrelated to outcome in both arms", so it is exact when the marker is not prognostic.
    """
    scores = np.asarray(scores, float)
    scores = scores[:, None] if scores.ndim == 1 else scores
    treated = np.asarray(treated, bool)
    observed = abs(choose_cutoff(scores, treated, time, event).z)
    arms = [np.nonzero(treated == a)[0] for a in (False, True)]
    as_good = 0
    for _ in range(permutations):
        idx = np.arange(len(treated))
        for arm in arms:
            idx[arm] = rng.permutation(arm)
        as_good += abs(choose_cutoff(scores[idx], treated, time, event).z) >= observed - 1e-12
    return (1 + as_good) / (1 + permutations)


def bootstrap_cutoffs(rng, scores, treated, time, event, repeats=200):
    """Re-run the search on resampled patients. Returns (quantile indices, cut-offs)."""
    n = len(treated)
    picks = [
        choose_cutoff(scores, treated, time, event, rng.multinomial(n, np.full(n, 1 / n)))
        for _ in range(repeats)
    ]
    return np.array([p.quantile_index for p in picks]), np.array([p.cutoff for p in picks])


def cross_validated_calls(rng, scores, treated, time, event, folds=5):
    """Call each patient with a cut-off chosen without that patient's fold."""
    scores = np.asarray(scores, float)
    scores = scores[:, None] if scores.ndim == 1 else scores
    n = len(treated)
    fold = rng.permutation(np.arange(n) % folds)
    calls = np.zeros(n, bool)
    for f in range(folds):
        train, test = fold != f, fold == f
        c = choose_cutoff(scores[train], treated[train], time[train], event[train])
        calls[test] = scores[test, c.quantile_index] <= c.cutoff
    return calls
