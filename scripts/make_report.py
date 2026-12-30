"""Turn results/*.json into results/summary.md and the figures. Needs matplotlib (dev extra)."""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent.parent / "results"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, SOFT, GRID = "#191919", "#666666", "#e7e7e7"
NOTE = "Simulated patients. Not evidence about any real drug or test."
plt.rcParams.update(
    {
        "font.size": 11,
        "axes.edgecolor": SOFT,
        "axes.labelcolor": SOFT,
        "xtick.color": SOFT,
        "ytick.color": SOFT,
        "text.color": INK,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.titlelocation": "left",
        "axes.titlesize": 11,
        "svg.hashsalt": "trop2lab",
    }
)


def load(name):
    return json.loads((HERE / f"{name}.json").read_text())


def save(fig, name, title):
    fig.suptitle(title, x=0.01, ha="left", fontsize=13, fontweight="bold")
    fig.text(0.01, 0.01, NOTE, fontsize=9, color=SOFT)
    fig.tight_layout(rect=(0, 0.04, 1, 0.97))
    fig.savefig(HERE / name, dpi=150, metadata={"Software": None})
    plt.close(fig)


def pct(x, digits=0):
    return f"{100 * x:.{digits}f}%"


def two_figures(x):
    return f"{int(float(f'{x:.2g}')):,}"


def table(head, rows):
    out = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    return out + ["| " + " | ".join(str(c) for c in r) + " |" for r in rows] + [""]


def figure_same_patients(r):
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.3), sharey=True)
    for ax, (world, title) in zip(
        axes,
        [
            ("marker means nothing", "World 1: the score means nothing"),
            ("predictive, sharp boundary", "World 2: the drug works only in true positives"),
        ],
        strict=True,
    ):
        h = r["worlds"][world]["histogram"]
        x, n = np.array(h["bins"]), r["settings"]["trials"]
        for key, color, label in (
            ("log_ratio_same_patients", ORANGE, "patients who chose it"),
            ("log_ratio_new_patients", BLUE, "new patients"),
        ):
            y = np.array(h[key]) / n * 100
            ax.stairs(y, x, color=color, linewidth=2, label=label)
            ax.stairs(y, x, color=color, alpha=0.1, fill=True)
        t = r["worlds"][world]["truth"]
        true = np.log(t["hr_positive"] / t["hr_negative"])
        ax.axvline(true, color=SOFT, linewidth=1.5, linestyle=(0, (6, 4)))
        ax.annotate(
            f"truth {np.exp(true):.2f}",
            (true, 1),
            xycoords=("data", "axes fraction"),
            xytext=(4, -10),
            textcoords="offset points",
            color=INK,
        )
        ticks = [0.25, 0.5, 1, 2, 4]
        ax.set_xticks(np.log(ticks), [f"{v:g}" for v in ticks])
        ax.set_title(title)
        ax.set_xlabel("Ratio of hazard ratios, positives over negatives (log scale)")
    axes[0].set_ylabel("Share of trials (%)")
    axes[1].legend(frameon=False, title="Cut-off judged on", loc="center right")
    save(
        fig,
        "fig_same_patients_twice.png",
        "A searched cut-off looks better on the patients that chose it",
    )


def figure_false_alarms(r):
    w = r["worlds"]["marker means nothing"]
    one = w["search over cut-offs, Q75 only"]["p_below_0.05"]
    many = w["search over cut-offs and 19 quantiles"]["p_below_0.05"]
    rows = [
        ("Cut-off fixed in advance", one["cut-off fixed in advance"]),
        ("Search over cut-offs", one["same patients"]),
        ("Search over cut-offs and 19 quantiles", many["same patients"]),
        ("Searched cut-off, tested on new patients", one["new patients"]),
        ("Search, with a p-value that pays for it", w["search-adjusted p below 0.05"]),
    ]
    fig, ax = plt.subplots(figsize=(9, 3.6))
    y = np.arange(len(rows))[::-1]
    ax.barh(y, [100 * v for _, v in rows], height=0.5, color=BLUE)
    for yy, (_, v) in zip(y, rows, strict=True):
        ax.text(max(100 * v, 5) + 0.7, yy, pct(v), va="center")
    ax.axvline(5, color=SOFT, linewidth=1.5, linestyle=(0, (6, 4)))
    ax.text(5.4, len(rows) - 0.45, "5%: what \u201cp < 0.05\u201d promises", color=INK, fontsize=10)
    ax.set_ylim(-0.5, len(rows) - 0.1)
    ax.set_yticks(y, [n for n, _ in rows], color=INK)
    ax.set_xlim(0, 60)
    ax.set_xlabel("Trials that call a useless score \u201csignificant\u201d (%)")
    save(fig, "fig_false_alarms.png", "Searching for a cut-off breaks the 5% promise")


def figure_measurement(r):
    rows = [x for x in r["rows"] if x["source"] != "reference"]
    base = r["rows"][0]["called_positive"] * 100
    fig, ax = plt.subplots(figsize=(9, 8))
    y, ticks, labels, last = 0, [], [], None
    for x in rows:
        y -= 2.3 if x["source"] != last else 1
        if x["source"] != last:
            ax.text(
                -0.02,
                y + 1,
                x["source"][0].upper() + x["source"][1:],
                fontweight="bold",
                transform=ax.get_yaxis_transform(),
                ha="right",
            )
        last = x["source"]
        v = 100 * x["called_positive"]
        ax.plot([base, v], [y, y], color=BLUE, linewidth=2)
        ax.plot(v, y, "o", color=BLUE, markersize=8, markeredgecolor="white")
        ax.text(
            max(v, base) + 1.5,
            y,
            f"{pct(x['agreement_with_truth'])} of calls correct",
            va="center",
            fontsize=10,
        )
        ticks.append(y)
        labels.append(x["level"])
    ax.axvline(base, color=SOFT, linewidth=1.5, linestyle=(0, (6, 4)), zorder=0)
    ax.text(base, 0, f"clean assay {base:.0f}%", ha="center", fontsize=10)
    ax.set_yticks(ticks, labels)
    ax.set_xlim(40, 112)
    ax.set_xticks([40, 50, 60, 70, 80, 90, 100])
    ax.set_ylim(y - 0.7, 0.8)
    ax.set_xlabel("Patients called positive with the cut-off locked at 0.56 (%)")
    save(
        fig,
        "fig_measurement_error.png",
        "Same patients, same cut-off: what each lab error does to the calls",
    )


def figure_sample_size(r):
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2), sharey=True)
    lines = [
        ("power_positives_only", BLUE, "Drug works, only positives enrolled"),
        ("power_everyone", ORANGE, "Drug works, everyone enrolled"),
        ("power_interaction", AQUA, "Positives benefit more than negatives"),
    ]
    for ax, (name, rows) in zip(axes, r["simulated"].items(), strict=True):
        n = [x["n"] for x in rows]
        for key, color, label in lines:
            ax.plot(
                n,
                [100 * x[key] for x in rows],
                color=color,
                linewidth=2,
                marker="o",
                markersize=5,
                label=label,
            )
        ax.axhline(80, color=SOFT, linewidth=1.5, linestyle=(0, (6, 4)), zorder=0)
        ax.text(805, 81.5, "80%", ha="right", fontsize=10)
        ax.grid(axis="y", color=GRID)
        ax.set_title(name[0].upper() + name[1:])
        ax.set_xlabel("Patients randomized")
        ax.set_ylim(0, 102)
    axes[0].set_ylabel("Trials that find it (%)")
    axes[0].legend(frameon=False, loc="lower right", fontsize=9.5)
    save(
        fig,
        "fig_sample_size.png",
        "Proving that a test is predictive takes far more patients than proving the drug works",
    )


def summary(e1, e2, e3, e4, e5, e6):
    d, t = e2["settings"]["design"], e6["settings"]["truth"]
    out = [
        "# Results",
        "",
        "**All patients are simulated.** These numbers describe how the statistics behave under",
        "stated assumptions. They are not evidence about datopotamab deruxtecan or any real test.",
        "",
        "Written by `scripts/make_report.py` from the JSON files in this folder. Do not edit.",
        "",
        "## Settings shared by all experiments",
        "",
        f"- Trial: {d['n']} patients, 1:1, joining over {d['accrual']:g} months, analyzed "
        f"{d['follow_up']:g} months after the last one joined, {pct(d['dropout_per_month'])} "
        "dropout per month.",
        f"- Control median {t['control_median']} months, exponential times. True positives: "
        f"{pct(t['prevalence'])} of patients.",
        f"- Score: Q75 of {e2['settings']['assay']['cells']} cells. Spread between patients "
        f"{t['score_spread']} and between cells {t['cell_spread']} on the logit scale. These two "
        "are this project's assumption: the real spreads are not published as numbers.",
        "- HR is a hazard ratio. Below 1 favors the drug, or the positives.",
        "",
        "## 1. Prognostic or predictive",
        "",
        f"True hazard ratios measured in one trial of {e1['settings']['n_large']:,} patients, and "
        f"what {e1['settings']['small_trials']:,} small trials conclude at p < 0.05 with the "
        "cut-off fixed at 0.56.",
        "",
    ]
    out += table(
        [
            "World",
            "Drug HR, positives",
            "Drug HR, negatives",
            "Positives vs negatives, control arm",
            "Small trials: positives do better, drug arm alone",
            "Small trials: interaction",
        ],
        [
            [
                k,
                f"{w['large_trial']['hr_positive']:.2f}",
                f"{w['large_trial']['hr_negative']:.2f}",
                f"{w['large_trial']['hr_marker_control']:.2f}",
                pct(w["small_trials_significant"]["positive vs negative, drug arm only"]),
                pct(w["small_trials_significant"]["treatment-by-marker interaction"]),
            ]
            for k, w in e1["worlds"].items()
        ],
    )
    out += [
        "The drug arm alone cannot tell a prognostic score from a predictive one. The control "
        "arm can.",
        "",
        "## 2. A cut-off judged on the patients that chose it",
        "",
    ]
    s = e2["settings"]
    out += [
        f"{s['trials']:,} trials per world for the cut-off search, {s['wide_trials']:,} for "
        f"the search that also tries 19 quantiles, {s['adjusted_trials']} for the adjusted p-value "
        f"({s['permutations']} shuffles each). Share of trials with interaction p < 0.05:",
        "",
    ]
    a, b = "search over cut-offs, Q75 only", "search over cut-offs and 19 quantiles"
    out += table(
        [
            "World",
            "Fixed at 0.56",
            "Searched",
            "Searched, 19 quantiles",
            "Searched, new patients",
            "Searched, p adjusted",
        ],
        [
            [
                k,
                pct(w[a]["p_below_0.05"]["cut-off fixed in advance"], 1),
                pct(w[a]["p_below_0.05"]["same patients"], 1),
                pct(w[b]["p_below_0.05"]["same patients"], 1),
                pct(w[a]["p_below_0.05"]["new patients"], 1),
                pct(w["search-adjusted p below 0.05"], 1),
            ]
            for k, w in e2["worlds"].items()
        ],
    )
    out += [
        "Share with p at or below 0.0098, the interaction p-value reported in the source study:",
        "",
    ]
    out += table(
        ["World", "Fixed at 0.56", "Searched", "Searched, 19 quantiles", "Searched, new patients"],
        [
            [
                k,
                pct(w[a]["p_at_or_below_0.0098"]["cut-off fixed in advance"], 1),
                pct(w[a]["p_at_or_below_0.0098"]["same patients"], 1),
                pct(w[b]["p_at_or_below_0.0098"]["same patients"], 1),
                pct(w[a]["p_at_or_below_0.0098"]["new patients"], 1),
            ]
            for k, w in e2["worlds"].items()
        ],
    )
    out += [
        'Median ratio of hazard ratios when the search says "low score, more benefit" '
        "(Q75 only), and the chosen cut-off (5th to 95th percentile over all trials):",
        "",
    ]
    out += table(
        ["World", "Same patients", "New patients", "Chosen cut-off"],
        [
            [
                k,
                f"{w[a]['when_low_is_better']['ratio_of_hr_same_patients'][1]:.2f}",
                f"{w[a]['when_low_is_better']['ratio_of_hr_new_patients'][1]:.2f}",
                f"{w[a]['chosen_cutoff'][0]:.2f} to {w[a]['chosen_cutoff'][2]:.2f}",
            ]
            for k, w in e2["worlds"].items()
        ],
    )
    out += [
        "![Distribution of the apparent effect](fig_same_patients_twice.png)",
        "",
        "![False alarms](fig_false_alarms.png)",
        "",
        "## 3. Does resampling the same patients prove a cut-off?",
        "",
    ]
    s = e3["settings"]
    out += [
        f"{s['trials_per_row']} trials per row. Each search was repeated on "
        f"{s['bootstrap_repeats']} bootstrap resamples, and checked with "
        "20 x 5-fold cross-validation.",
        "",
    ]
    rows = []
    for k, w in e3["worlds"].items():
        for name, x in w.items():
            same = x["share of resamples choosing within 0.01 of the same cut-off"]
            rows.append(
                [
                    k,
                    name,
                    x["trials"],
                    f"{pct(same[1])} ({pct(same[0])} to {pct(same[2])})",
                    f"{x['size of interaction z, same patients (median)']:.2f}",
                    f"{x['interaction z, cross-validated (median)']:.2f}",
                    pct(x["cross-validated z below -1.96"]),
                ]
            )
    out += table(
        [
            "World",
            "Trials counted",
            "Number",
            "Resamples within 0.01 of the same cut-off, median (5th to 95th percentile)",
            "Size of z, same patients",
            "z, cross-validated",
            "Cross-validated z below -1.96",
        ],
        rows,
    )
    out += [
        "## 4. Measurement error",
        "",
        "Predictive world, cut-off locked at 0.56. The same "
        f"{e4['settings']['n_for_agreement']:,} patients read by each assay. Power is from "
        f"{e4['settings']['power_trials']:,} trials of {e4['settings']['design']['n']} "
        "patients.",
        "",
    ]
    out += table(
        [
            "Error",
            "Level",
            "Called positive",
            "Calls changed",
            "Calls correct",
            "Drug HR, positives",
            "Drug HR, negatives",
            "Power, interaction",
        ],
        [
            [
                x["source"],
                x["level"],
                pct(x["called_positive"]),
                pct(x["calls_changed_from_reference"]),
                pct(x["agreement_with_truth"]),
                f"{x['hr_positive']:.2f}",
                f"{x['hr_negative']:.2f}",
                pct(x["interaction_power_n221"]),
            ]
            for x in e4["rows"]
        ],
    )
    out += [
        "![Measurement error](fig_measurement_error.png)",
        "",
        "## 5. Prevalence",
        "",
        f"Predictive world with an everyday mix of small lab errors, {e5['settings']['n']:,} "
        "patients per row. Events are for 80% power at a two-sided 5% level, to two figures.",
        "",
    ]
    out += table(
        [
            "Truly positive",
            "Called positive",
            "Called positive who truly are",
            "Drug HR, everyone",
            "Drug HR, called positive",
            "Events, everyone",
            "Events, positives only",
        ],
        [
            [
                pct(x["truly_positive"]),
                pct(x["called_positive"]),
                pct(x["called_positive_who_truly_are"]),
                f"{x['hr_everyone']:.2f}",
                f"{x['hr_called_positive']:.2f}",
                two_figures(x["events_everyone"]),
                two_figures(x["events_positives_only"]),
            ]
            for x in e5["rows"]
        ],
    )
    out += [
        "## 6. Sample size",
        "",
        f"Drug HR {t['hr_positive']} in true positives and {t['hr_negative']:g} in true "
        f"negatives. {e6['settings']['trials']:,} trials per point.",
        "",
    ]
    for name, rows in e6["simulated"].items():
        out += [f"**{name[0].upper() + name[1:]}**", ""]
        out += table(
            [
                "Patients randomized",
                "Drug works, everyone",
                "Drug works, positives only",
                "Interaction",
            ],
            [
                [
                    x["n"],
                    pct(x["power_everyone"]),
                    pct(x["power_positives_only"]),
                    pct(x["power_interaction"]),
                ]
                for x in rows
            ],
        )
    g = e6["formula"]
    out += [
        f"Formulas for 80% power: {g['events, positives only, HR 0.55']} events "
        f"({g['patients, positives only']} patients, about "
        f"{g['patients screened to find them']} screened) to show the drug works in positives. "
        f"{g['events, interaction, ratio 0.55']} events "
        f"({g['patients, interaction']} patients) to show that positives benefit more than "
        "negatives.",
        "",
        "![Sample size](fig_sample_size.png)",
        "",
    ]
    (HERE / "summary.md").write_text("\n".join(out))


def main():
    names = [
        "1_prognostic_vs_predictive",
        "2_same_patients_twice",
        "3_resampling",
        "4_measurement_error",
        "5_prevalence",
        "6_sample_size",
    ]
    data = [load(n) for n in names]
    figure_same_patients(data[1])
    figure_false_alarms(data[1])
    figure_measurement(data[3])
    figure_sample_size(data[5])
    summary(*data)


if __name__ == "__main__":
    main()
