import numpy as np
import pytest

from trop2lab.nmr import (
    cell_nmr,
    fraction_at_or_below,
    is_positive,
    optical_density,
    patient_score,
)


def test_optical_density_known_values():
    assert optical_density([255, 25.5, 2.55]) == pytest.approx([0, 1, 2])


def test_cell_nmr_by_hand():
    # Lesson example: 0.30 / (0.30 + 0.20) = 0.60; equal stain = 0.50; membrane only = 1.
    assert cell_nmr([0.30, 0.25, 0.4], [0.20, 0.25, 0.0]) == pytest.approx([0.6, 0.5, 1.0])


def test_unstained_cell_has_no_ratio_and_is_not_scored():
    r = cell_nmr([0.0, 0.2], [0.0, 0.2])
    assert np.isnan(r[0]) and r[1] == 0.5
    assert patient_score(r) == 0.5
    assert fraction_at_or_below(r) == 1.0


def test_all_unstained_patient_must_be_excluded():
    assert np.isnan(patient_score([np.nan, np.nan]))
    with pytest.raises(ValueError):
        is_positive([np.nan])


def test_negative_od_rejected():
    with pytest.raises(ValueError):
        cell_nmr([-0.1], [0.2])


def test_lesson_patient():
    cells = [0.42, 0.47, 0.50, 0.52, 0.55, 0.58, 0.61, 0.66]
    assert patient_score(cells) == 0.58  # the sixth of eight cells
    assert fraction_at_or_below(cells) == 5 / 8
    assert not is_positive(patient_score(cells))


@pytest.mark.parametrize("cells", [4, 7, 100, 333])
def test_score_rule_equals_fraction_rule(rng, cells):
    """Q75 <= cutoff must mean exactly 'at least 75% of cells at or below the cutoff'."""
    nmr = rng.uniform(0.3, 0.8, (400, cells))
    for cutoff in (0.5, 0.56, 0.62):
        by_score = is_positive(patient_score(nmr), cutoff)
        by_fraction = fraction_at_or_below(nmr, cutoff) >= 0.75 - 1e-12
        assert np.array_equal(by_score, by_fraction)


def test_three_decimal_rounding_is_applied_before_the_cutoff():
    assert is_positive(patient_score([0.5604] * 10))
    assert not is_positive(patient_score([0.5606] * 10))
