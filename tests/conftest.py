import numpy as np
import pytest


@pytest.fixture
def rng():
    return np.random.default_rng(20261230)


@pytest.fixture
def leukemia():
    """Freireich 1963 remission times (weeks), the standard textbook survival example."""
    drug = "6 6 6 6+ 7 9+ 10 10+ 11+ 13 16 17+ 19+ 20+ 22 23 25+ 32+ 32+ 34+ 35+".split()
    placebo = "1 1 2 2 3 4 4 5 5 8 8 8 8 11 11 12 12 15 17 22 23".split()
    rows = drug + placebo
    time = np.array([float(r.rstrip("+")) for r in rows])
    event = np.array([not r.endswith("+") for r in rows])
    on_placebo = np.array([0] * len(drug) + [1] * len(placebo))
    return time, event, on_placebo
