import numpy as np
import pytest

from trop2lab.nmr import cell_nmr, patient_score
from trop2lab.power import event_probability
from trop2lab.simulate import (
    Assay,
    Design,
    Truth,
    draw_true_scores,
    log_hazard_ratios,
    measure_cells,
    simulate_cohort,
    simulate_outcomes,
)
from trop2lab.survival import cox, interaction_scan


def test_prevalence_is_the_one_requested(rng):
    for p in (0.2, 0.66, 0.9):
        t = Truth(prevalence=p)
        assert np.mean(draw_true_scores(rng, 100000, t) <= t.boundary) == pytest.approx(p, abs=0.01)


def test_measured_score_approaches_the_true_score(rng):
    t = Truth()
    true = draw_true_scores(rng, 200, t)
    measured = patient_score(cell_nmr(*measure_cells(rng, true, t, Assay(cells=20000))))
    assert np.max(np.abs(measured - true)) < 0.006


def scores_with(assay):
    """Same patients and same cells under another assay."""
    truth = Truth()
    true = draw_true_scores(np.random.default_rng(1), 300, truth)
    od = measure_cells(np.random.default_rng(2), true, truth, assay)
    return patient_score(cell_nmr(*od))


def test_stain_strength_cancels_in_the_ratio():
    clean = scores_with(Assay())
    assert np.array_equal(clean, scores_with(Assay(gain=2.0)))
    assert np.array_equal(clean, scores_with(Assay(gain_sd=0.5)))


def test_background_and_mix_up_pull_the_ratio_to_one_half():
    clean = scores_with(Assay())
    for assay in (Assay(offset=0.1), Assay(bleed=0.2)):
        moved = scores_with(assay)
        assert np.all(np.abs(moved - 0.5) <= np.abs(clean - 0.5) + 0.002)
        high = clean > 0.56
        assert np.mean(moved <= 0.56) > np.mean(clean <= 0.56)  # so more patients turn positive
        assert np.all(moved[high] < clean[high])


def test_complete_mix_up_erases_the_score():
    assert np.all(scores_with(Assay(bleed=0.5)) == 0.5)


def test_large_trial_returns_the_true_hazard_ratios(rng):
    t = Truth(hr_negative=0.9, hr_positive=0.5, hr_marker_control=0.7)
    c = simulate_cohort(rng, t, Design(n=60000), Assay(cells=4))
    beta, se = interaction_scan(c.time, c.event, c.treated, c.truly_positive)
    truth = np.log([0.9, 0.7, 0.5 / 0.9])
    assert np.all(np.abs(beta[0] - truth) < 4 * se[0])
    assert np.max(se[0]) < 0.03


def test_arms_are_balanced_and_events_match_the_formula(rng):
    d = Design(n=50001, dropout_per_month=0.03)
    t = Truth(control_median=5.0)
    treated, time, event = simulate_outcomes(rng, np.full(d.n, 0.5), t, d)
    assert treated.sum() == 25000
    expected = event_probability(np.log(2) / 5, d.accrual, d.follow_up, 0.03)
    assert event.mean() == pytest.approx(expected, abs=0.01)
    assert time.max() <= d.accrual + d.follow_up


def test_no_effect_means_no_effect(rng):
    treated, time, event = simulate_outcomes(rng, np.full(20000, 0.5), Truth(), Design(n=20000))
    fit = cox(treated[:3000], time[:3000], event[:3000])
    assert abs(fit.beta[0]) < 4 * fit.se[0]


def test_gradual_truth_is_half_way_at_the_boundary():
    t = Truth(hr_negative=1.0, hr_positive=0.5, width=1.0)
    _, drug = log_hazard_ratios(np.array([0.01, 0.56, 0.99]), t)
    assert np.exp(drug) == pytest.approx([0.5, np.sqrt(0.5), 1.0], abs=1e-3)


def test_same_seed_same_patients():
    a, b = (simulate_cohort(np.random.default_rng(5), Truth(), Design(n=30)) for _ in range(2))
    assert np.array_equal(a.nmr, b.nmr) and np.array_equal(a.time, b.time)
