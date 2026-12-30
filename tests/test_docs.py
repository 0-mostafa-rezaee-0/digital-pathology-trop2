"""The lesson and README quote results. This fails if the numbers and the text drift apart."""

import json
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).parent.parent


def load(name):
    return json.loads((ROOT / "results" / f"{name}.json").read_text())


def pct(x):
    return f"{100 * x:.0f}%"


@pytest.fixture(scope="module")
def lesson():
    return re.sub(r"\s+", " ", (ROOT / "docs" / "lesson.md").read_text())


def test_every_result_file_says_simulated():
    files = list((ROOT / "results").glob("*.json"))
    assert len(files) == 6
    assert all(json.loads(f.read_text())["simulated_patients_only"] for f in files)


def test_cutoff_search_numbers(lesson):
    r = load("2_same_patients_twice")["worlds"]
    useless, real = r["marker means nothing"], r["predictive, sharp boundary"]
    one, wide = "search over cut-offs, Q75 only", "search over cut-offs and 19 quantiles"
    readme = re.sub(r"\s+", " ", (ROOT / "README.md").read_text())
    searched = pct(useless[one]["p_below_0.05"]["same patients"])
    widest = pct(useless[wide]["p_below_0.05"]["same patients"])
    assert f"**{searched}** gave p below 0.05" in lesson
    assert f"in 1,000 trials: **{widest}**" in lesson
    assert f"p < 0.05 in {searched} of trials, and in {widest}" in readme
    small = [pct(useless[k]["p_at_or_below_0.0098"]["same patients"]) for k in (one, wide)]
    assert f"it appeared in {small[0]}, and in {small[1]}" in lesson
    for block, text in ((useless, "was {:.2f}. In new patients it was {:.2f}"),
                        (real, "was {:.2f} on the same patients and {:.2f} on new ones")):
        w = block[one]["when_low_is_better"]
        assert text.format(w["ratio_of_hr_same_patients"][1],
                           w["ratio_of_hr_new_patients"][1]) in lesson


def test_other_quoted_numbers(lesson):
    e1 = load("1_prognostic_vs_predictive")["worlds"]["prognostic only"]["small_trials_significant"]
    assert f"in {pct(e1['positive vs negative, drug arm only'])} of trials" in lesson
    rows = {(x["source"], x["level"]): x for x in load("4_measurement_error")["rows"]}
    clean = pct(rows["reference", "300 cells, no error"]["called_positive"])
    haze = rows["background offset (OD)", "+0.10"]
    assert f"rose from {clean} to {pct(haze['called_positive'])}" in lesson
    assert all(x["calls_changed_from_reference"] == 0 for (s, _), x in rows.items() if "gain" in s)
    f = load("6_sample_size")["formula"]
    assert f"**{f['events, positives only, HR 0.55']} events**" in lesson
    assert f"**{f['events, interaction, ratio 0.55']} events**" in lesson


def test_resampling_numbers(lesson):
    r = load("3_resampling")["worlds"]
    lucky = "only trials with p <= 0.0098 and low is better"
    same = "share of resamples choosing within 0.01 of the same cut-off"
    cv = "cross-validated z below -1.96"
    useless, real = r["marker means nothing"], r["predictive, sharp boundary"]
    assert f"false alarm in only {pct(useless['any trial'][cv])} of them" in lesson
    a, b = (pct(w[lucky][same][1]) for w in (useless, real))
    assert f"in about {a} of redraws for the useless score and {b} for the real one" in lesson
    a, b = (pct(w[lucky][cv]) for w in (useless, real))
    assert f"in {a} of the useless trials and in {b} of the real ones" in lesson


def test_lesson_explains_and_is_finished(lesson):
    assert "@@" not in lesson
    assert "every experiment in this lesson uses simulated patients" in lesson.replace("*", "")
