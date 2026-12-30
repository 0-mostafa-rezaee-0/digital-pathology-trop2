import numpy as np
import pytest

from trop2lab.survival import (
    _cox_derivatives,
    cox,
    interaction_fit,
    interaction_scan,
    kaplan_meier,
    logrank,
    median_survival,
    two_sided_p,
)

lifelines = pytest.importorskip("lifelines")


def random_trial(rng, n=300, tied=False):
    t, b = rng.integers(0, 2, n), rng.integers(0, 2, n)
    time = rng.exponential(np.exp(0.3 * t - 0.2 * b + 0.5 * t * b)) * 6
    limit = rng.uniform(1, 15, n)
    event, time = time <= limit, np.minimum(time, limit)
    return (np.ceil(time) if tied else time), event, t, b


# Published answers for the leukemia data


def test_kaplan_meier_textbook(leukemia):
    time, event, placebo = leukemia
    t, s = kaplan_meier(time[placebo == 0], event[placebo == 0])
    assert list(t) == [6, 7, 10, 13, 16, 22, 23]
    assert s == pytest.approx([0.857, 0.807, 0.753, 0.690, 0.627, 0.538, 0.448], abs=6e-4)
    assert median_survival(time[placebo == 0], event[placebo == 0]) == 23
    assert median_survival(time[placebo == 1], event[placebo == 1]) == 8


def test_logrank_textbook(leukemia):
    chi2, p = logrank(*leukemia)
    assert chi2 == pytest.approx(16.79, abs=0.005)
    assert p == pytest.approx(4.2e-5, rel=0.02)


@pytest.mark.parametrize("ties,beta,se", [("breslow", 1.5092, 0.4096), ("efron", 1.5721, 0.4124)])
def test_cox_textbook(leukemia, ties, beta, se):
    time, event, placebo = leukemia
    fit = cox(placebo, time, event, ties)
    assert fit.converged
    assert fit.beta[0] == pytest.approx(beta, abs=1e-4)
    assert fit.se[0] == pytest.approx(se, abs=1e-4)


def test_normal_p_value():
    assert two_sided_p(1.959964) == pytest.approx(0.05, abs=1e-6)


# An independent implementation


@pytest.mark.parametrize("tied", [False, True])
def test_cox_matches_lifelines(rng, tied):
    import pandas as pd

    time, event, t, b = random_trial(rng, tied=tied)
    mine = interaction_fit(time, event, t, b)
    df = pd.DataFrame({"T": t, "B": b, "TB": t * b, "time": time, "event": event})
    ref = lifelines.CoxPHFitter().fit(df, "time", "event", fit_options={"precision": 1e-10})
    x = np.column_stack([t, b, t * b]).astype(float)
    _, gradient, _ = _cox_derivatives(x, time, event, mine.beta, "efron")
    assert np.max(np.abs(gradient)) < 1e-8  # mine sits exactly on the maximum
    assert mine.beta == pytest.approx(ref.params_.to_numpy(), abs=1e-5)  # lifelines stops earlier
    assert mine.se == pytest.approx(ref.standard_errors_.to_numpy(), abs=1e-5)


def test_km_and_logrank_match_lifelines(rng):
    from lifelines.statistics import logrank_test

    time, event, t, _ = random_trial(rng, tied=True)
    ref = lifelines.KaplanMeierFitter().fit(time, event)
    u, s = kaplan_meier(time, event)
    assert s == pytest.approx(ref.survival_function_at_times(u).to_numpy())
    g = t == 1
    r = logrank_test(time[g], time[~g], event[g], event[~g])
    assert logrank(time, event, g)[0] == pytest.approx(r.test_statistic)


# The fast scan must agree with the plain version


@pytest.mark.parametrize("tied", [False, True])
def test_scan_matches_one_by_one(rng, tied):
    time, event, t, _ = random_trial(rng, 150, tied)
    score = rng.normal(size=150)
    cuts = np.quantile(score, [0.2, 0.4, 0.6, 0.8])
    beta, se = interaction_scan(time, event, t, score[:, None] <= cuts)
    for j, c in enumerate(cuts):
        fit = interaction_fit(time, event, t, score <= c, ties="breslow")
        assert beta[j] == pytest.approx(fit.beta, abs=1e-6)
        assert se[j] == pytest.approx(fit.se, abs=1e-6)


def test_scan_weights_equal_repeated_rows(rng):
    time, event, t, b = random_trial(rng, 120)
    w = rng.multinomial(120, np.full(120, 1 / 120))
    idx = np.repeat(np.arange(120), w)
    a = interaction_scan(time, event, t, b, weight=w)
    r = interaction_scan(time[idx], event[idx], t[idx], b[idx])
    assert a[0] == pytest.approx(r[0], abs=1e-7)
    assert a[1] == pytest.approx(r[1], abs=1e-7)


def test_scan_refuses_a_group_without_events():
    time = np.arange(1.0, 9)
    t = np.array([0, 1] * 4)
    b = np.array([0, 0, 0, 0, 1, 1, 1, 1])
    event = np.array([1, 1, 1, 1, 1, 0, 1, 0], bool)  # no events in treated positives
    beta, _ = interaction_scan(time, event, t, b)
    assert np.all(np.isnan(beta))
