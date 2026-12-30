# scripts

`make_report.py` reads `results/*.json` and writes `results/summary.md` and the figures.

```bash
python -m trop2lab            # all six experiments, about 20 minutes on 4 cores
python -m trop2lab 5_prevalence   # one experiment
python scripts/make_report.py
```

The random seed is fixed, so the same code gives the same numbers.
