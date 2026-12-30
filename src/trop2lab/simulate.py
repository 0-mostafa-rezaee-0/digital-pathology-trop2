"""Simulated patients. No real patient, slide or trial record is used anywhere.

The chain is: a patient's true cell mix -> cells -> optical densities as an assay reads them
-> per-cell NMR -> patient score -> a two-arm trial whose outcomes follow the *true* biology.
"""

from __future__ import annotations

from dataclasses import dataclass
from statistics import NormalDist

import numpy as np

from .nmr import PUBLISHED_CUTOFF, PUBLISHED_QUANTILE, cell_nmr, patient_score


def logit(p):
    p = np.asarray(p, float)
    return np.log(p / (1 - p))


def expit(x):
    return 1 / (1 + np.exp(-np.asarray(x, float)))


@dataclass(frozen=True)
class Truth:
    """What is really going on. The analyst in the simulation never sees this.

    hr_negative / hr_positive: drug versus control among truly negative / positive patients.
    hr_marker_control: positive versus negative on control. Below 1 means a prognostic marker.
    width: 0 gives a sharp biological boundary. Larger values blend the two groups over that
    distance on the logit scale, so that no single cut-off is "the true one".
    """

    hr_negative: float = 1.0
    hr_positive: float = 1.0
    hr_marker_control: float = 1.0
    boundary: float = PUBLISHED_CUTOFF
    prevalence: float = 0.66
    width: float = 0.0
    control_median: float = 4.2  # months
    score_spread: float = 0.35  # between-patient SD of the true score, logit scale
    cell_spread: float = 0.30  # between-cell SD within a tumor, logit scale


@dataclass(frozen=True)
class Assay:
    """How the lab and scanner distort the two optical densities of each cell.

    observed = gain * (true, with some membrane signal bleeding into cytoplasm and back)
               + offset + cell noise, floored at zero
    """

    cells: int = 300
    gain: float = 1.0  # stain strength for the whole site; cancels in the ratio
    gain_sd: float = 0.0  # slide-to-slide SD of log gain
    offset: float = 0.0  # background OD added to both compartments; does not cancel
    offset_sd: float = 0.0  # slide-to-slide SD of the background
    bleed: float = 0.0  # share of each compartment's signal read in the other one
    cell_noise: float = 0.0  # SD of OD error per cell and compartment
    section_sd: float = 0.0  # real difference between two cuts of one tumor, logit scale


@dataclass(frozen=True)
class Design:
    n: int = 221
    accrual: float = 12.0  # months over which patients join
    follow_up: float = 12.0  # months from the last patient joining to the analysis
    dropout_per_month: float = 0.01


@dataclass
class Cohort:
    true_score: np.ndarray
    truly_positive: np.ndarray
    treated: np.ndarray
    time: np.ndarray
    event: np.ndarray
    nmr: np.ndarray  # (patients, cells), as measured

    def score(self, quantile=PUBLISHED_QUANTILE):
        return patient_score(self.nmr, quantile)

    def __len__(self):
        return len(self.time)


def draw_true_scores(rng, n, truth: Truth):
    """True patient score (quantile 0.75 of an endless supply of cells, read perfectly)."""
    z = NormalDist().inv_cdf(truth.prevalence)
    centre = float(logit(truth.boundary)) - z * truth.score_spread
    return expit(rng.normal(centre, truth.score_spread, n))


def measure_cells(rng, true_score, truth: Truth, assay: Assay = Assay()):
    """Membrane OD, cytoplasm OD, each (patients, cells), as the assay reads them."""
    n, m = len(true_score), assay.cells
    z = NormalDist().inv_cdf(PUBLISHED_QUANTILE)
    middle = logit(true_score) - z * truth.cell_spread
    middle = middle + rng.normal(0, 1, n) * assay.section_sd
    ratio = expit(middle[:, None] + truth.cell_spread * rng.normal(0, 1, (n, m)))
    # Overall stain level: unrelated to the ratio and to outcome.
    level = 0.35 * np.exp(0.4 * rng.normal(0, 1, (n, 1)) + 0.25 * rng.normal(0, 1, (n, m)))
    membrane, cytoplasm = 2 * level * ratio, 2 * level * (1 - ratio)
    b = assay.bleed
    mixed = (1 - b) * membrane + b * cytoplasm, (1 - b) * cytoplasm + b * membrane
    gain = assay.gain * np.exp(assay.gain_sd * rng.normal(0, 1, (n, 1)))
    offset = assay.offset + assay.offset_sd * rng.normal(0, 1, (n, 1))
    out = []
    for od in mixed:
        noise = assay.cell_noise * rng.normal(0, 1, (n, m)) if assay.cell_noise else 0.0
        out.append(np.maximum(gain * od + offset + noise, 0.0))
    return out[0], out[1]


def log_hazard_ratios(true_score, truth: Truth):
    """Per patient: (log HR of the marker on control, log HR of drug versus control)."""
    distance = logit(truth.boundary) - logit(true_score)  # positive side = low score
    if truth.width > 0:
        share = expit(distance / (truth.width / 4))
    else:
        share = (distance >= 0).astype(float)
    drug = (1 - share) * np.log(truth.hr_negative) + share * np.log(truth.hr_positive)
    return share * np.log(truth.hr_marker_control), drug


def simulate_outcomes(rng, true_score, truth: Truth, design: Design = Design()):
    """1:1 randomized arms with exponential times, dropout and a fixed analysis date."""
    n = len(true_score)
    treated = rng.permutation(np.arange(n) % 2).astype(bool)
    marker, drug = log_hazard_ratios(true_score, truth)
    hazard = np.log(2) / truth.control_median * np.exp(marker + drug * treated)
    progression = rng.exponential(1 / hazard)
    entered = rng.uniform(0, design.accrual, n)
    censored = design.accrual + design.follow_up - entered
    if design.dropout_per_month > 0:
        censored = np.minimum(censored, rng.exponential(1 / design.dropout_per_month, n))
    return treated, np.minimum(progression, censored), progression <= censored


def simulate_cohort(rng, truth: Truth, design: Design = Design(), assay: Assay = Assay()):
    true_score = draw_true_scores(rng, design.n, truth)
    nmr = cell_nmr(*measure_cells(rng, true_score, truth, assay))
    treated, time, event = simulate_outcomes(rng, true_score, truth, design)
    return Cohort(true_score, true_score <= truth.boundary, treated, time, event, nmr)
