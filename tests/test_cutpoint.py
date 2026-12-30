import numpy as np
import pytest

from trop2lab.cutpoint import (
    adjusted_p,
    bootstrap_cutoffs,
    candidate_cutoffs,
    choose_cutoff,
    cross_validated_calls,
    evaluate_cutoff,
)
from trop2lab.simulate import Assay, Design, Truth, simulate_cohort
from trop2lab.survival import cox, interaction_fit

FEW_CELLS = Assay(cells=60)


def cohort(rng, truth, n=221):
    c = simulate_cohort(rng, truth, Design(n=n), FEW_CELLS)
    return c, c.score()


def test_candidates_respect_the_prevalence_limits():
    assert candidate_cutoffs(np.arange(1, 11)).tolist() == [2, 3, 4, 5, 6, 7, 8]


def test_choice_is_the_smallest_p_by_brute_force(rng):
    c, s = cohort(rng, Truth(hr_positive=0.6), 120)
    pick = choose_cutoff(s, c.treated, c.time, c.event)
    ps = {v: interaction_fit(c.time, c.event, c.treated, s <= v).p(2) for v in candidate_cutoffs(s)}
    assert pick.cutoff == min(ps, key=ps.get)
    assert pick.p == pytest.approx(min(ps.values()), rel=1e-4)


def test_a_strong_sharp_marker_is_found_near_its_boundary(rng):
    c, s = cohort(rng, Truth(hr_negative=1.5, hr_positive=0.2), 1500)
    pick = choose_cutoff(s, c.treated, c.time, c.event)
    assert pick.cutoff == pytest.approx(0.56, abs=0.015)
    assert pick.z < 0


def test_hazard_ratio_in_positives_and_its_interval(rng):
    """The joint model must give the same effect as a model with a separate arm effect per group."""
    c, s = cohort(rng, Truth(hr_positive=0.6))
    e = evaluate_cutoff(s, 0.56, c.treated, c.time, c.event)
    b = s <= 0.56
    fit = cox(np.column_stack([c.treated & ~b, b, c.treated & b]), c.time, c.event)
    joint = [e["hr_positive"], e["hr_positive_low"], e["hr_positive_high"]]
    assert joint == pytest.approx(fit.hr(2))
    assert e["hr_negative"] == pytest.approx(fit.hr(0)[0])


def test_search_inflates_and_adjustment_repairs():
    """Useless marker: the searched p is below 0.05 far too often, the adjusted p is not."""
    useless = Truth(hr_negative=0.75, hr_positive=0.75)
    raw, fixed, repaired = [], [], []
    for seed in range(120):
        rng = np.random.default_rng([77, seed])
        c, s = cohort(rng, useless, 120)
        raw.append(choose_cutoff(s, c.treated, c.time, c.event).p < 0.05)
        fixed.append(evaluate_cutoff(s, 0.56, c.treated, c.time, c.event)["p_interaction"] < 0.05)
        if seed < 60:
            repaired.append(adjusted_p(rng, s, c.treated, c.time, c.event, 39) <= 0.05)
    assert np.mean(raw) > 0.2
    assert np.mean(fixed) < 0.12
    assert np.mean(repaired) < 0.17


def test_resampling_tools_run_and_stay_in_range(rng):
    c, s = cohort(rng, Truth(hr_positive=0.5))
    q, cuts = bootstrap_cutoffs(rng, s, c.treated, c.time, c.event, 20)
    assert set(q) == {0} and np.all(np.isin(cuts, s))
    calls = cross_validated_calls(rng, s, c.treated, c.time, c.event)
    assert 0.1 < calls.mean() < 0.9
