"""The six experiments behind results/. All patients are simulated.

Run with ``python -m trop2lab`` (see README.md). Every experiment returns plain dictionaries that
hold its settings next to its numbers, so a result can never be read without its assumptions.
"""

from __future__ import annotations

import os
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, replace
from math import log

import numpy as np

from .cutpoint import (
    adjusted_p,
    bootstrap_cutoffs,
    choose_cutoff,
    cross_validated_calls,
)
from .nmr import PUBLISHED_CUTOFF, cell_nmr
from .power import (
    event_probability,
    events_for_interaction,
    events_for_treatment_effect,
    positive_predictive_value,
    power_from_events,
)
from .simulate import (
    Assay,
    Cohort,
    Design,
    Truth,
    draw_true_scores,
    measure_cells,
    simulate_cohort,
    simulate_outcomes,
)
from .survival import interaction_scan, logrank, median_survival, two_sided_p

SEED = 20261230
PUBLISHED_P = 0.0098  # interaction p reported for PFS in the source study, used as a yardstick

# Worlds. HR 0.75 is the PFS hazard ratio reported for all patients in TROPION-Lung01. The
# predictive world is a round-number caricature of the published pattern, not a fit to it.
USELESS = Truth(hr_negative=0.75, hr_positive=0.75)
PROGNOSTIC = Truth(hr_negative=0.75, hr_positive=0.75, hr_marker_control=0.5)
PREDICTIVE = Truth(hr_negative=1.0, hr_positive=0.55)
BOTH = Truth(hr_negative=1.0, hr_positive=0.55, hr_marker_control=0.6)
GRADUAL = replace(PREDICTIVE, width=1.5)

QUANTILES = tuple(round(0.05 * k, 2) for k in range(1, 20))  # 5% to 95%, as in the QCS papers
WORKERS = os.cpu_count() or 1


def parallel(function, jobs, seed):
    """Run ``function(rng, job)`` for every job, each with its own reproducible stream."""
    seeds = np.random.SeedSequence(seed).spawn(len(jobs))
    with ProcessPoolExecutor(WORKERS) as pool:
        return list(
            pool.map(_call, [(function, s, j) for s, j in zip(seeds, jobs, strict=True)],
                     chunksize=max(1, len(jobs) // (WORKERS * 8)))
        )


def _call(args):
    function, seed, job = args
    return function(np.random.default_rng(seed), job)


def quick_effects(c: Cohort, positive):
    """Hazard ratios and interaction z for one definition of positive."""
    beta, se = interaction_scan(c.time, c.event, c.treated, positive)
    b = beta[0]
    return {
        "hr_positive": float(np.exp(b[0] + b[2])),
        "hr_negative": float(np.exp(b[0])),
        "hr_marker_control": float(np.exp(b[1])),
        "ratio_of_hr": float(np.exp(b[2])),
        "z": float(b[2] / se[0, 2]),
    }


def share(x):
    return float(np.mean(x))


def spread(x):
    """5th, 50th and 95th percentile."""
    return [float(v) for v in np.nanpercentile(x, [5, 50, 95])]


# 1. Prognostic or predictive? -----------------------------------------------------------------


def _e1(rng, truth):
    c = simulate_cohort(rng, truth)
    pos = c.score() <= PUBLISHED_CUTOFF
    drug = c.treated
    p_drug_arm = logrank(c.time[drug], c.event[drug], pos[drug])[1]
    return p_drug_arm < 0.05, two_sided_p(quick_effects(c, pos)["z"]) < 0.05


def prognostic_vs_predictive(trials=2000, big=40000):
    worlds = {
        "marker means nothing": USELESS,
        "prognostic only": PROGNOSTIC,
        "predictive only": PREDICTIVE,
        "both": BOTH,
    }
    out = {}
    for k, (name, truth) in enumerate(worlds.items()):
        rng = np.random.default_rng([SEED, 1, k])
        c = simulate_cohort(rng, truth, Design(n=big))
        pos = c.score() <= PUBLISHED_CUTOFF
        medians = {
            f"{arm}, {status}": median_survival(c.time[m], c.event[m])
            for arm, a in (("drug", c.treated), ("control", ~c.treated))
            for status, s in (("positive", pos), ("negative", ~pos))
            for m in (a & s,)
        }
        hits = np.array(parallel(_e1, [truth] * trials, [SEED, 1, k, 1]))
        out[name] = {
            "truth": asdict(truth),
            "large_trial": quick_effects(c, pos) | {"median_months": medians},
            "small_trials_significant": {
                "positive vs negative, drug arm only": share(hits[:, 0]),
                "treatment-by-marker interaction": share(hits[:, 1]),
            },
        }
    return {
        "settings": {"n_large": big, "n_small": Design().n, "small_trials": trials,
                     "cutoff": PUBLISHED_CUTOFF, "assay": asdict(Assay())},
        "worlds": out,
    }


# 2. A cut-off judged on the patients that chose it ----------------------------------------------


def _e2(rng, job):
    truth, quantiles = job
    c, new = simulate_cohort(rng, truth), simulate_cohort(rng, truth)
    scores = np.column_stack([c.score(q) for q in quantiles])
    pick = choose_cutoff(scores, c.treated, c.time, c.event)
    q = quantiles[pick.quantile_index]
    found = quick_effects(c, scores[:, pick.quantile_index] <= pick.cutoff)
    held = quick_effects(new, new.score(q) <= pick.cutoff)
    fixed = quick_effects(c, c.score() <= PUBLISHED_CUTOFF)
    return [found["z"], found["ratio_of_hr"], found["hr_positive"], found["hr_negative"],
            held["z"], held["ratio_of_hr"], held["hr_positive"], held["hr_negative"],
            fixed["z"], fixed["ratio_of_hr"], q, pick.cutoff]


def _summary_e2(r):
    p = lambda z: np.array([two_sided_p(v) for v in z])  # noqa: E731
    low = r[:, 0] < 0  # the search found "low score = more benefit"
    return {
        "p_below_0.05": {"same patients": share(p(r[:, 0]) < 0.05),
                         "new patients": share(p(r[:, 4]) < 0.05),
                         "cut-off fixed in advance": share(p(r[:, 8]) < 0.05)},
        "p_at_or_below_0.0098": {"same patients": share(p(r[:, 0]) <= PUBLISHED_P),
                                 "new patients": share(p(r[:, 4]) <= PUBLISHED_P),
                                 "cut-off fixed in advance": share(p(r[:, 8]) <= PUBLISHED_P)},
        "found_low_is_better": share(low),
        "when_low_is_better": {
            "ratio_of_hr_same_patients": spread(r[low, 1]),
            "ratio_of_hr_new_patients": spread(r[low, 5]),
            "hr_positive_same_patients": spread(r[low, 2]),
            "hr_positive_new_patients": spread(r[low, 6]),
            "hr_negative_same_patients": spread(r[low, 3]),
            "hr_negative_new_patients": spread(r[low, 7]),
        },
        "chosen_cutoff": spread(r[:, 11]),
    }


def _e2_adjusted(rng, job):
    truth, permutations = job
    c = simulate_cohort(rng, truth)
    return adjusted_p(rng, c.score(), c.treated, c.time, c.event, permutations)


def same_patients_twice(trials=2000, wide_trials=1000, adjusted_trials=400, permutations=99):
    out = {}
    for k, (name, truth) in enumerate({"marker means nothing": USELESS,
                                       "predictive, sharp boundary": PREDICTIVE,
                                       "predictive, gradual": GRADUAL}.items()):
        r = np.array(parallel(_e2, [(truth, (0.75,))] * trials, [SEED, 2, k, 0]))
        w = np.array(parallel(_e2, [(truth, QUANTILES)] * wide_trials, [SEED, 2, k, 1]))
        adj = np.array(parallel(_e2_adjusted, [(truth, permutations)] * adjusted_trials,
                                [SEED, 2, k, 2]))
        out[name] = {
            "truth": asdict(truth),
            "search over cut-offs, Q75 only": _summary_e2(r),
            "search over cut-offs and 19 quantiles": _summary_e2(w),
            "search-adjusted p below 0.05": share(adj <= 0.05),
            "histogram": {
                "bins": [round(v, 3) for v in np.linspace(-1.6, 1.6, 41)],
                "log_ratio_same_patients": np.histogram(
                    np.clip(np.log(r[:, 1]), -1.6, 1.6), np.linspace(-1.6, 1.6, 41))[0].tolist(),
                "log_ratio_new_patients": np.histogram(
                    np.clip(np.log(r[:, 5]), -1.6, 1.6), np.linspace(-1.6, 1.6, 41))[0].tolist(),
            },
        }
    return {
        "settings": {"design": asdict(Design()), "trials": trials, "wide_trials": wide_trials,
                     "adjusted_trials": adjusted_trials, "permutations": permutations,
                     "allowed_prevalence": [0.2, 0.8], "assay": asdict(Assay())},
        "worlds": out,
    }


# 3. Does resampling the same patients show that a cut-off is real? ------------------------------


def _e3(rng, job):
    truth, repeats, tolerance, striking = job
    while True:
        c = simulate_cohort(rng, truth)
        s = c.score()
        pick = choose_cutoff(s, c.treated, c.time, c.event)
        if not striking or (pick.p <= PUBLISHED_P and pick.z < 0):
            break
    _, cuts = bootstrap_cutoffs(rng, s, c.treated, c.time, c.event, repeats)
    cv = [quick_effects(c, cross_validated_calls(rng, s, c.treated, c.time, c.event))["z"]
          for _ in range(20)]
    return abs(pick.z), share(np.abs(cuts - pick.cutoff) <= tolerance), float(np.median(cv))


def resampling(trials=300, repeats=200, tolerance=0.01):
    """Two samples per world: any trial, and only trials whose search gave a striking result."""
    out = {}
    for k, (name, truth) in enumerate({"marker means nothing": USELESS,
                                       "predictive, sharp boundary": PREDICTIVE,
                                       "predictive, gradual": GRADUAL}.items()):
        block = {}
        for striking, label in ((False, "any trial"),
                                (True, "only trials with p <= 0.0098 and low is better")):
            x = np.array(parallel(_e3, [(truth, repeats, tolerance, striking)] * trials,
                                  [SEED, 3, k, int(striking)]))
            block[label] = {
                "trials": trials,
                "share of resamples choosing within 0.01 of the same cut-off": spread(x[:, 1]),
                "size of interaction z, same patients (median)": float(np.median(x[:, 0])),
                "interaction z, cross-validated (median)": float(np.median(x[:, 2])),
                "cross-validated z below -1.96": share(x[:, 2] < -1.96),
            }
        out[name] = block
    return {"settings": {"trials_per_row": trials, "bootstrap_repeats": repeats,
                         "tolerance": tolerance, "cross_validation": "20 x 5-fold, median z",
                         "design": asdict(Design())},
            "worlds": out}


# 4. Measurement error ---------------------------------------------------------------------------


def _cohort(streams, truth, design, assay):
    """Separate random streams, so that changing the assay leaves patients and outcomes alone."""
    true_score = draw_true_scores(streams[0], design.n, truth)
    treated, time, event = simulate_outcomes(streams[1], true_score, truth, design)
    nmr = cell_nmr(*measure_cells(streams[2], true_score, truth, assay))
    return Cohort(true_score, true_score <= truth.boundary, treated, time, event, nmr)


def _e4_big(_, job):
    """Same patients and same outcomes for every assay: only the reading changes."""
    assay, n = job
    c = _cohort([np.random.default_rng([SEED, 4, k]) for k in range(3)], PREDICTIVE, Design(n=n),
                assay)
    pos, t = c.score() <= PUBLISHED_CUTOFF, c.truly_positive
    e = quick_effects(c, pos)
    return {"called_positive": share(pos), "truly_positive": share(t),
            "agreement_with_truth": share(pos == t),
            "sensitivity": share(pos[t]), "specificity": share(~pos[~t]),
            "hr_positive": e["hr_positive"], "hr_negative": e["hr_negative"], "_calls": pos}


def _e4_power(rng, assay):
    c = _cohort(rng.spawn(3), PREDICTIVE, Design(), assay)
    return two_sided_p(quick_effects(c, c.score() <= PUBLISHED_CUTOFF)["z"]) < 0.05


ASSAYS = {
    "reference": [("300 cells, no error", Assay())],
    "stain strength (gain)": [(f"x {g}", Assay(gain=g)) for g in (0.5, 0.8, 1.25, 2.0)],
    "background offset (OD)": [(f"{o:+.2f}", Assay(offset=o)) for o in (0.02, 0.05, 0.1, 0.2)],
    "membrane/cytoplasm mix-up": [(f"{int(b * 100)}%", Assay(bleed=b))
                                  for b in (0.05, 0.1, 0.2, 0.3)],
    "noise per cell (OD)": [(f"SD {s}", Assay(cell_noise=s)) for s in (0.02, 0.05, 0.1)],
    "tumor cells scored": [(f"{m}", Assay(cells=m)) for m in (20, 50, 100)],
    "section-to-section difference": [(f"SD {s}", Assay(section_sd=s)) for s in (0.1, 0.2, 0.3)],
}


def measurement_error(n=20000, trials=1000):
    jobs = [(group, label, a) for group, rows in ASSAYS.items() for label, a in rows]
    big = parallel(_e4_big, [(a, n) for _, _, a in jobs], [SEED, 4, 0])
    reference = big[0]["_calls"]
    rows = []
    for (group, label, a), b in zip(jobs, big, strict=True):
        b["calls_changed_from_reference"] = share(b.pop("_calls") != reference)
        power = share(parallel(_e4_power, [a] * trials, [SEED, 4, 9]))  # same trials for each
        rows.append({"source": group, "level": label} | b | {"interaction_power_n221": power})
    return {"settings": {"truth": asdict(PREDICTIVE), "cutoff": PUBLISHED_CUTOFF,
                         "n_for_agreement": n, "power_trials": trials, "design": asdict(Design())},
            "rows": rows}


# 5. Prevalence ----------------------------------------------------------------------------------

EVERYDAY = Assay(cells=300, gain_sd=0.15, offset_sd=0.015, bleed=0.03, cell_noise=0.02,
                 section_sd=0.12)


def _e5(rng, job):
    truth, assay, n = job
    c = simulate_cohort(rng, truth, Design(n=n), assay)
    pos, t = c.score() <= PUBLISHED_CUTOFF, c.truly_positive
    e = quick_effects(c, pos)
    # The overall drug effect: same model with a coin flip as the "marker", both halves averaged.
    coin = quick_effects(c, rng.permutation(n) < n // 2)
    return [share(t), share(pos), share(pos & t), share(pos & ~t), log(e["hr_positive"]),
            log(e["hr_negative"]), (log(coin["hr_positive"]) + log(coin["hr_negative"])) / 2]


def prevalence(n=50000, repeats=12):
    grid = [0.1, 0.2, 0.3, 0.44, 0.55, 0.66, 0.8, 0.9]
    jobs = [(replace(PREDICTIVE, prevalence=p), EVERYDAY, n) for p in grid for _ in range(repeats)]
    runs = np.array(parallel(_e5, jobs, [SEED, 5])).reshape(len(grid), repeats, -1).mean(axis=1)
    rows = []
    for p, (true, called, both, wrong, log_pos, log_neg, log_all) in zip(grid, runs, strict=True):
        sensitivity, specificity = both / true, 1 - wrong / (1 - true)
        hr_all, hr_pos = float(np.exp(log_all)), float(np.exp(log_pos))
        rows.append({
            "truly_positive": p, "called_positive": float(called),
            "sensitivity": float(sensitivity), "specificity": float(specificity),
            "called_positive_who_truly_are": float(both / called),
            "called_positive_who_truly_are_formula": float(
                positive_predictive_value(sensitivity, specificity, true)),
            "hr_everyone": hr_all, "hr_called_positive": hr_pos,
            "hr_called_negative": float(np.exp(log_neg)),
            "events_everyone": events_for_treatment_effect(hr_all),
            "events_positives_only": events_for_treatment_effect(hr_pos),
        })
    return {"settings": {"truth": asdict(PREDICTIVE), "assay": asdict(EVERYDAY),
                         "n": n * repeats,
                         "note": "events for 80% power, two-sided alpha 0.05, 1:1"},
            "rows": rows}


# 6. Sample size ---------------------------------------------------------------------------------


def _e6(rng, job):
    truth, assay, n = job
    c = simulate_cohort(rng, truth, Design(n=n), assay)
    pos = c.score() <= PUBLISHED_CUTOFF
    beta, se = interaction_scan(c.time, c.event, c.treated, pos)
    p_all = logrank(c.time, c.event, c.treated)[1]
    # Enriched trial: the same number of patients, every one of them called positive.
    enriched = [np.column_stack([c.time, c.event, c.treated])[pos]]
    while sum(map(len, enriched)) < n:
        x = simulate_cohort(rng, truth, Design(n=n), assay)
        called = x.score() <= PUBLISHED_CUTOFF
        enriched.append(np.column_stack([x.time, x.event, x.treated])[called])
    p_enriched = logrank(*np.concatenate(enriched)[:n].T)[1]
    return (p_all < 0.05, p_enriched < 0.05,
            two_sided_p(beta[0, 2] / se[0, 2]) < 0.05 if np.isfinite(se[0, 2]) else False,
            c.event.mean())


def sample_size(trials=1000):
    grid = [50, 75, 100, 150, 221, 300, 400, 600, 800]
    truth = PREDICTIVE
    out = {}
    for k, (name, assay) in enumerate({"perfect assay": Assay(),
                                       "everyday assay error": EVERYDAY}.items()):
        rows = []
        for j, n in enumerate(grid):
            r = np.array(parallel(_e6, [(truth, assay, n)] * trials, [SEED, 6, k, j]), float)
            rows.append({"n": n, "power_everyone": share(r[:, 0]),
                         "power_positives_only": share(r[:, 1]),
                         "power_interaction": share(r[:, 2]), "event_share": share(r[:, 3])})
        out[name] = rows
    d = Design()
    base = log(2) / truth.control_median
    p_event = {hr: event_probability(base * hr, d.accrual, d.follow_up, d.dropout_per_month)
               for hr in (1.0, 0.55)}
    pos_event = (p_event[1.0] + p_event[0.55]) / 2
    share_pos = truth.prevalence * pos_event / (
        truth.prevalence * pos_event + (1 - truth.prevalence) * p_event[1.0])
    ev_pos = events_for_treatment_effect(0.55)
    ev_int = events_for_interaction(0.55, share_pos)
    all_event = truth.prevalence * pos_event + (1 - truth.prevalence) * p_event[1.0]
    formula = {
        "events, positives only, HR 0.55": ev_pos,
        "patients, positives only": int(np.ceil(ev_pos / pos_event)),
        "patients screened to find them": int(np.ceil(ev_pos / pos_event / truth.prevalence)),
        "events, interaction, ratio 0.55": ev_int,
        "patients, interaction": int(np.ceil(ev_int / all_event)),
        "share of events in positives": share_pos,
        "power of positives-only trial with n=100": power_from_events(0.55, 100 * pos_event),
    }
    return {"settings": {"truth": asdict(truth), "design": asdict(d), "trials": trials,
                         "everyday_assay": asdict(EVERYDAY)},
            "simulated": out, "formula": formula}


EXPERIMENTS = {
    "1_prognostic_vs_predictive": prognostic_vs_predictive,
    "2_same_patients_twice": same_patients_twice,
    "3_resampling": resampling,
    "4_measurement_error": measurement_error,
    "5_prevalence": prevalence,
    "6_sample_size": sample_size,
}
