import numpy as np
import pytest

from trop2lab.power import (
    events_for_interaction,
    events_for_treatment_effect,
    positive_predictive_value,
    power_from_events,
)


def test_schoenfeld_published_values():
    # Widely tabulated: HR 0.5 needs 66 events (80% power) and HR 0.7 needs 331 (90% power).
    assert events_for_treatment_effect(0.5) == 66
    assert events_for_treatment_effect(0.7, power=0.9) == 331


def test_interaction_costs_four_times_as_much():
    exact = events_for_interaction(0.6, 0.5) / events_for_treatment_effect(0.6)
    assert exact == pytest.approx(4, rel=0.01)


def test_power_inverts_the_event_formula():
    n = events_for_treatment_effect(0.7, power=0.8)
    assert power_from_events(0.7, n) == pytest.approx(0.8, abs=0.003)


def test_ppv_by_hand():
    # 1000 people, 10% truly positive, 90%/90% test: 90 true and 90 false positives.
    assert positive_predictive_value(0.9, 0.9, 0.1) == pytest.approx(0.5)


def test_formula_against_simulated_trials():
    from trop2lab.survival import logrank

    hr, hits, events = 0.6, 0, 0
    rng = np.random.default_rng(8)
    for _ in range(600):
        t = np.arange(150) % 2 == 0
        time = rng.exponential(np.where(t, 1 / hr, 1.0))
        event = time < 1.5
        hits += logrank(np.minimum(time, 1.5), event, t)[1] < 0.05
        events += event.sum()
    assert hits / 600 == pytest.approx(power_from_events(hr, events / 600), abs=0.06)
