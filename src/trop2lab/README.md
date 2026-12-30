# trop2lab

| File | What it does |
|---|---|
| `nmr.py` | Optical density, ratio per cell, patient score, positive or negative |
| `simulate.py` | Simulated patients: true biology, cells, lab errors, two-arm trial |
| `survival.py` | Kaplan-Meier, log-rank and Cox regression, plus a fast scan of many cut-offs |
| `cutpoint.py` | Search for a cut-off, adjusted p-value, bootstrap, cross-validation |
| `power.py` | Sample size formulas and predictive value |
| `experiments.py` | The six experiments behind [results](../../results/README.md) |
| `__main__.py` | Command line: `python -m trop2lab` |

Only NumPy is needed.
