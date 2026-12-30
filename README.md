# TROP2 biomarker lab

**Live demo:** https://digital-pathology-trop2.vercel.app

How does a computed score become a test that decides who gets a drug, and how does that go wrong? This
project answers with the TROP2 normalized membrane ratio (NMR), a published lung cancer score, and
**simulated patients**, so that the truth is known.

> **Every patient here is simulated.** This is a teaching project. It is not a medical device and not
> evidence about any drug or test.

- **Learn:** [docs/lesson.md](docs/lesson.md), a plain-English lesson that stands alone
- **Play:** the page in [web](web/README.md). Set the truth, pick a cut-off, lock it, and watch it
  hold or fail
- **Check:** [results/summary.md](results/summary.md) for all numbers,
  [docs/sources.md](docs/sources.md) for the evidence

## The score

For each tumor cell, NMR = membrane OD / (membrane OD + cytoplasm OD), using mean optical densities.
A patient is positive when at least 75% of tumor cells have NMR at or below 0.56. **Low is
positive.** The rule is published. The original code, models and patient data are not, so this is an
independent rebuild of the definition and the statistics, not of the original software.

## What the simulations show

Settings: trials of 221 patients, half on the drug, 2,000 trials per result unless
[summary.md](results/summary.md) says otherwise.

1. **Searching for a cut-off breaks the 5% promise.** With a useless score, the best-looking cut-off
   gave p < 0.05 in 32% of trials, and in 48% when the search also tried 19 ways to summarize the
   cells. On new patients the same cut-offs gave 4%.
2. **A real effect gets exaggerated.** With a true ratio of hazard ratios of 0.55, the search
   reported 0.44 on the same patients and 0.62 on new ones.
3. **One arm is not enough.** A score that is only prognostic separated patients on the drug in 81%
   of trials. The interaction test against control was not fooled.
4. **A ratio forgives an even change in stain strength, not background.** Doubling all stain changed
   no call. A background of 0.10 OD raised positives from 66% to 74%.
5. **Resampling cannot rescue a lucky trial.** Among trials with a striking p-value (0.0098 or less),
   cross-validation looked convincing in 68% with a useless score and in 70% with a real one. Over all
   useless-score trials it was honest: 1% false alarms.
6. **Predictive claims are expensive.** About 88 events show that the drug works in positives. About
   382 show that positives gain more than negatives.

![A searched cut-off looks better on the patients that chose it](results/fig_same_patients_twice.png)

None of this shows that 0.56 is wrong. It shows how to read a p-value that comes from the same
patients who chose the cut-off.

## Run it

```bash
python -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"
pytest                              # tests, about half a minute
python -m http.server -d web 8000   # the page, at http://localhost:8000
python -m trop2lab 5_prevalence     # one experiment
python scripts/make_report.py       # tables and figures
```

A few lines of Python:

```python
from trop2lab.nmr import cell_nmr, is_positive, patient_score

cells = cell_nmr(membrane_od=[0.30, 0.25, 0.20, 0.28], cytoplasm_od=[0.20, 0.25, 0.30, 0.24])
score = patient_score(cells)   # 0.538: three of the four cells are at or below it
is_positive(score)             # True
```

## Folders

| Folder | Content |
|---|---|
| [docs](docs/README.md) | The lesson and the sources |
| [src](src/README.md) | The Python package |
| [tests](tests/README.md) | Tests against known answers |
| [scripts](scripts/README.md) | Report builder |
| [results](results/README.md) | Numbers and figures |
| [web](web/README.md) | The demo page |

See [STATUS.md](STATUS.md) for what is done and what is not, and [DEPLOY.md](DEPLOY.md) for Vercel.

## Part of a series

One of eight research demos on digital scores in cancer pathology. All of them are on [one page](https://digital-pathology-score.vercel.app).
