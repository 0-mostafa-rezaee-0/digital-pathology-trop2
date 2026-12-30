"""Small survival toolbox: Kaplan-Meier, log-rank and Cox regression, NumPy only.

Everything here is checked against textbook results and against ``lifelines`` in
tests/test_survival.py.
"""

from __future__ import annotations

from dataclasses import dataclass
from math import erfc, exp, sqrt

import numpy as np


def two_sided_p(z):
    return erfc(abs(float(z)) / sqrt(2.0))


def kaplan_meier(time, event):
    """Return (event times, survival just after each)."""
    t, e = np.asarray(time, float), np.asarray(event, bool)
    times, deaths = np.unique(t[e], return_counts=True)
    at_risk = len(t) - np.searchsorted(np.sort(t), times, side="left")
    return times, np.cumprod(1 - deaths / at_risk)


def median_survival(time, event):
    """First time the Kaplan-Meier curve is at or below one half; inf if it never is."""
    t, s = kaplan_meier(time, event)
    below = np.nonzero(s <= 0.5 + 1e-12)[0]
    return float(t[below[0]]) if len(below) else float("inf")


def logrank(time, event, group):
    """Two-group log-rank test. Returns (chi-square, p)."""
    t, e, g = np.asarray(time, float), np.asarray(event, bool), np.asarray(group, bool)
    times, d = np.unique(t[e], return_counts=True)
    n = len(t) - np.searchsorted(np.sort(t), times, side="left")
    n1 = g.sum() - np.searchsorted(np.sort(t[g]), times, side="left")
    share = n1 / n
    variance = np.sum(d * share * (1 - share) * (n - d) / np.maximum(n - 1, 1))
    if variance == 0:
        return 0.0, 1.0
    chi2 = ((e & g).sum() - np.sum(d * share)) ** 2 / variance
    return float(chi2), two_sided_p(sqrt(chi2))


@dataclass
class CoxFit:
    beta: np.ndarray
    se: np.ndarray
    cov: np.ndarray
    loglik: float
    loglik_null: float
    converged: bool

    def p(self, j):
        return two_sided_p(self.beta[j] / self.se[j])

    def hr(self, j):
        """(hazard ratio, 95% low, 95% high)."""
        b, s = self.beta[j], self.se[j]
        return exp(b), exp(b - 1.959964 * s), exp(b + 1.959964 * s)


def _cox_derivatives(x, time, event, beta, ties):
    eta = x @ beta
    w = np.exp(eta - eta.max())
    loglik, grad = 0.0, np.zeros(x.shape[1])
    info = np.zeros((x.shape[1],) * 2)
    for u in np.unique(time[event]):
        risk, dead = time >= u, (time == u) & event
        d = int(dead.sum())
        s0, s1 = w[risk].sum(), w[risk] @ x[risk]
        s2 = (x[risk] * w[risk, None]).T @ x[risk]
        d0, d1 = w[dead].sum(), w[dead] @ x[dead]
        d2 = (x[dead] * w[dead, None]).T @ x[dead]
        loglik += eta[dead].sum() - d * eta.max()
        grad += x[dead].sum(axis=0)
        for k in range(d):
            f = k / d if ties == "efron" else 0.0
            a0, a1, a2 = s0 - f * d0, s1 - f * d1, s2 - f * d2
            loglik -= np.log(a0)
            grad -= a1 / a0
            info += a2 / a0 - np.outer(a1, a1) / a0**2
    return loglik, grad, info


def cox(x, time, event, ties="efron", max_iter=50, tol=1e-10):
    """Cox proportional hazards by Newton-Raphson with step halving."""
    if ties not in ("efron", "breslow"):
        raise ValueError("ties must be 'efron' or 'breslow'")
    x = np.asarray(x, float)
    x = x[:, None] if x.ndim == 1 else x
    time, event = np.asarray(time, float), np.asarray(event, bool)
    beta = np.zeros(x.shape[1])
    loglik, grad, info = _cox_derivatives(x, time, event, beta, ties)
    null, converged = loglik, False
    for _ in range(max_iter):
        step = np.linalg.solve(info, grad)
        for _ in range(30):
            new = _cox_derivatives(x, time, event, beta + step, ties)
            if new[0] >= loglik - 1e-12:
                break
            step = step / 2
        beta, gain = beta + step, new[0] - loglik
        loglik, grad, info = new
        if abs(gain) < tol and np.max(np.abs(step)) < 1e-7:
            converged = True
            break
        if np.max(np.abs(beta)) > 20:  # a group with no events: the estimate runs to infinity
            break
    cov = np.linalg.pinv(info)
    return CoxFit(beta, np.sqrt(np.diag(cov)), cov, loglik, null, converged)


def interaction_fit(time, event, treated, positive, ties="efron"):
    """hazard = h0(t) exp(b0 T + b1 B + b2 T B); exp(b2) is the ratio of hazard ratios."""
    t, b = np.asarray(treated, float), np.asarray(positive, float)
    return cox(np.column_stack([t, b, t * b]), time, event, ties)


# --- Many cut-offs at once -----------------------------------------------------------------


def interaction_scan(time, event, treated, positive, weight=None, max_iter=25):
    """Fit the interaction model for many candidate marker definitions in one go.

    ``positive`` has shape (n, K), one column per candidate. ``weight`` holds whole-number
    bootstrap counts. Ties use Breslow's method, which equals Efron's when no times are tied.
    Returns (beta, se), each (K, 3), in the order treatment, marker, interaction. A candidate
    with an arm-by-marker group that has no events gets NaN: its estimate does not exist.

    The covariates are 0/1, so patients fall in four groups and each risk set is four counts.
    That makes the search over cut-offs fast enough to repeat thousands of times.
    """
    time, event = np.asarray(time, float), np.asarray(event, bool)
    treated, positive = np.asarray(treated, bool), np.asarray(positive, bool)
    if positive.ndim == 1:
        positive = positive[:, None]
    w = np.ones(len(time)) if weight is None else np.asarray(weight, float)

    order = np.argsort(-time, kind="stable")
    time, event, treated, w = time[order], event[order], treated[order], w[order]
    positive = positive[order]

    group = treated[:, None].astype(np.int8) + 2 * positive.astype(np.int8)  # 0, T, B, TB
    member = np.stack([(group == g) * w[:, None] for g in range(4)])  # (4, n, K)
    # Everyone tied with patient i is at risk at i's time: read the count at the end of the tie.
    last = np.searchsorted(-time, -time, side="right") - 1
    at_risk = np.cumsum(member, axis=1)[:, last][:, event]  # (4, events, K)
    deaths = member[:, event].sum(axis=1)  # (4, K)
    ew = w[event][:, None]

    k = positive.shape[1]
    ok = np.all(deaths > 0, axis=0)
    beta, se = np.full((k, 3), np.nan), np.full((k, 3), np.nan)
    if not ok.any():
        return beta, se
    at_risk, deaths = at_risk[:, :, ok], deaths[:, ok]
    observed = np.stack([deaths[1] + deaths[3], deaths[2] + deaths[3], deaths[3]], axis=1)

    b = np.zeros((int(ok.sum()), 3))
    for _ in range(max_iter):
        r1 = at_risk[1] * np.exp(b[:, 0])
        r2 = at_risk[2] * np.exp(b[:, 1])
        r3 = at_risk[3] * np.exp(b.sum(axis=1))
        s0 = at_risk[0] + r1 + r2 + r3
        s0 = np.where(s0 > 0, s0, 1.0)  # only possible where the event weight is zero
        pt, pb, pi = (r1 + r3) / s0, (r2 + r3) / s0, r3 / s0
        grad = observed - np.stack([(ew * p).sum(axis=0) for p in (pt, pb, pi)], axis=1)
        info = np.empty((len(b), 3, 3))
        info[:, 0, 0] = (ew * pt * (1 - pt)).sum(axis=0)
        info[:, 1, 1] = (ew * pb * (1 - pb)).sum(axis=0)
        info[:, 2, 2] = (ew * pi * (1 - pi)).sum(axis=0)
        info[:, 0, 1] = info[:, 1, 0] = (ew * (pi - pt * pb)).sum(axis=0)
        info[:, 0, 2] = info[:, 2, 0] = (ew * pi * (1 - pt)).sum(axis=0)
        info[:, 1, 2] = info[:, 2, 1] = (ew * pi * (1 - pb)).sum(axis=0)
        cov = np.linalg.pinv(info)
        step = np.clip(np.einsum("kij,kj->ki", cov, grad), -2, 2)
        b = b + step
        if np.max(np.abs(step)) < 1e-9:
            break
    beta[ok] = b
    se[ok] = np.sqrt(np.einsum("kii->ki", cov))
    return beta, se
