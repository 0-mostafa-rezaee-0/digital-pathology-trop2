"""From stained pixels to a patient call: the TROP2 normalized membrane ratio (NMR).

Published definitions followed here (see docs/sources.md):

* per cell, NMR = mean membrane OD / (mean membrane OD + mean cytoplasm OD);
* a tumor is biomarker positive when at least 75% of its tumor cells have NMR <= 0.56,
  written "Q75 <= 0.56";
* NMR values are rounded to three decimals before use.

Low is positive. A low ratio means relatively more TROP2 inside the cell.
"""

from __future__ import annotations

import numpy as np

PUBLISHED_CUTOFF = 0.56
PUBLISHED_QUANTILE = 0.75


def optical_density(intensity, white=255.0):
    """OD = -log10(I / I0). ``intensity`` is the transmitted light of the DAB channel."""
    i = np.clip(np.asarray(intensity, dtype=float), 1.0, white)
    return -np.log10(i / white)


def cell_nmr(membrane_od, cytoplasm_od):
    """NMR for each cell from its two mean optical densities.

    A cell with no stain in either compartment has no ratio and returns NaN.
    """
    m = np.asarray(membrane_od, dtype=float)
    c = np.asarray(cytoplasm_od, dtype=float)
    if np.any(m < 0) or np.any(c < 0):
        raise ValueError("optical density cannot be negative")
    total = m + c
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(total > 0, m / total, np.nan)


def patient_score(nmr, quantile=PUBLISHED_QUANTILE, axis=-1, decimals=3):
    """The smallest NMR value that at least ``quantile`` of the scored cells do not exceed.

    This "inverted CDF" quantile makes ``score <= cutoff`` exactly the same statement as
    "at least 75% of cells are at or below the cutoff". The usual interpolated quantile does not.
    """
    if not 0 < quantile <= 1:
        raise ValueError("quantile must be in (0, 1]")
    x = np.round(np.asarray(nmr, dtype=float), decimals)
    x = np.sort(np.moveaxis(x, axis, -1), axis=-1)  # NaN sorts to the end
    n = np.sum(~np.isnan(x), axis=-1)
    # The small tolerance stops 0.75 * 100 from landing on 76 through rounding error.
    k = np.maximum(np.ceil(quantile * n - 1e-9).astype(int) - 1, 0)
    score = np.take_along_axis(x, k[..., None], axis=-1)[..., 0]
    return np.where(n > 0, score, np.nan)


def fraction_at_or_below(nmr, cutoff=PUBLISHED_CUTOFF, axis=-1, decimals=3):
    """Share of scored cells with NMR at or below the cutoff."""
    x = np.round(np.asarray(nmr, dtype=float), decimals)
    scored = ~np.isnan(x)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.sum((x <= cutoff) & scored, axis=axis) / np.sum(scored, axis=axis)


def is_positive(score, cutoff=PUBLISHED_CUTOFF):
    """Biomarker call. An unscorable patient (NaN) is an error, not a silent negative."""
    s = np.asarray(score, dtype=float)
    if np.any(np.isnan(s)):
        raise ValueError("some patients have no score; exclude them before calling")
    return s <= cutoff
