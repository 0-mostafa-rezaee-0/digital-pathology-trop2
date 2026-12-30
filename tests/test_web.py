"""The browser code must give the numbers of the Python code."""

import json
import shutil
import subprocess
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from trop2lab.cutpoint import candidate_cutoffs, choose_cutoff, evaluate_cutoff, scan_cutoffs
from trop2lab.experiments import BOTH, quick_effects
from trop2lab.power import events_for_interaction, events_for_treatment_effect
from trop2lab.simulate import Assay, Design, simulate_cohort
from trop2lab.survival import median_survival

pytestmark = pytest.mark.skipif(shutil.which("node") is None, reason="Node.js is not installed")
HERE = Path(__file__).parent
SCRIPT = HERE / "web_parity.mjs"
TRUTH_JS = {"hrNegative": 1.0, "hrPositive": 0.55, "hrMarkerControl": 0.6}


@pytest.fixture(scope="module")
def both():
    rng = np.random.default_rng(3)
    c = simulate_cohort(rng, BOTH, Design(n=160), Assay(cells=37, cell_noise=0.02))
    c.nmr[5, 3] = np.nan  # a cell without stain must be skipped by both
    nmr = [[None if np.isnan(v) else v for v in row] for row in c.nmr.tolist()]
    payload = {"nmr": nmr, "treated": c.treated.astype(int).tolist(), "time": c.time.tolist(),
               "event": c.event.tolist(), "truth": TRUTH_JS}
    run = subprocess.run(["node", str(SCRIPT)], input=json.dumps(payload), text=True,
                         capture_output=True, check=True, timeout=120)
    return c, json.loads(run.stdout)


def test_scores_match(both):
    c, js = both
    assert js["score"] == pytest.approx(c.score().tolist(), abs=1e-12)


def test_scan_and_choice_match(both):
    c, js = both
    s = c.score()
    cuts, beta, se = scan_cutoffs(s, c.treated, c.time, c.event)
    z = beta[:, 2] / se[:, 2]
    keep = ~np.isnan(z)
    assert [r["cutoff"] for r in js["scan"]] == pytest.approx(cuts[keep].tolist())
    assert [r["z"] for r in js["scan"]] == pytest.approx(z[keep].tolist(), abs=1e-6)
    assert js["best"]["cutoff"] == choose_cutoff(s, c.treated, c.time, c.event).cutoff
    assert len(cuts) == len(candidate_cutoffs(s))


def test_reported_effects_match(both):
    c, js = both
    e = evaluate_cutoff(c.score(), js["best"]["cutoff"], c.treated, c.time, c.event)
    keys = ["prevalence", "hr_positive", "hr_positive_low", "hr_positive_high", "hr_negative",
            "hr_marker_control", "ratio_of_hr", "z", "p_interaction"]
    assert js["evaluated"] == pytest.approx([e[k] for k in keys], rel=1e-5)
    assert js["median"] == pytest.approx(median_survival(c.time, c.event))


def test_formulas_match(both):
    _, js = both
    assert js["quantiles"] == pytest.approx([-3.090232, -0.841621, 0, 0.841621, 1.959964], abs=2e-6)
    assert js["events"] == [events_for_treatment_effect(0.55),
                            events_for_treatment_effect(0.75, power=0.9),
                            events_for_interaction(0.55, 0.64)]


def test_the_two_simulators_agree_on_a_large_trial(both):
    _, js = both
    c = simulate_cohort(np.random.default_rng(4), replace(BOTH), Design(n=40000), Assay(cells=60))
    pos = c.score() <= 0.56
    e, big = quick_effects(c, pos), js["big"]
    assert big["positive"] == pytest.approx(pos.mean(), abs=0.012)
    assert big["events"] == pytest.approx(c.event.mean(), abs=0.012)
    for mine, theirs in (("hr_positive", "hrPositive"), ("hr_negative", "hrNegative"),
                         ("hr_marker_control", "marker")):
        assert big[theirs] == pytest.approx(e[mine], rel=0.08)
    drug_pos = c.treated & pos
    assert big["medianDrugPositive"] == pytest.approx(
        median_survival(c.time[drug_pos], c.event[drug_pos]), rel=0.06)
