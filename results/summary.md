# Results

**All patients are simulated.** These numbers describe how the statistics behave under
stated assumptions. They are not evidence about datopotamab deruxtecan or any real test.

Written by `scripts/make_report.py` from the JSON files in this folder. Do not edit.

## Settings shared by all experiments

- Trial: 221 patients, 1:1, joining over 12 months, analyzed 12 months after the last one joined, 1% dropout per month.
- Control median 4.2 months, exponential times. True positives: 66% of patients.
- Score: Q75 of 300 cells. Spread between patients 0.35 and between cells 0.3 on the logit scale. These two are this project's assumption: the real spreads are not published as numbers.
- HR is a hazard ratio. Below 1 favors the drug, or the positives.

## 1. Prognostic or predictive

True hazard ratios measured in one trial of 40,000 patients, and what 2,000 small trials conclude at p < 0.05 with the cut-off fixed at 0.56.

| World | Drug HR, positives | Drug HR, negatives | Positives vs negatives, control arm | Small trials: positives do better, drug arm alone | Small trials: interaction |
|---|---|---|---|---|---|
| marker means nothing | 0.76 | 0.73 | 0.98 | 5% | 6% |
| prognostic only | 0.74 | 0.75 | 0.52 | 81% | 4% |
| predictive only | 0.55 | 0.98 | 1.03 | 73% | 47% |
| both | 0.55 | 0.97 | 0.61 | 100% | 44% |

The drug arm alone cannot tell a prognostic score from a predictive one. The control arm can.

## 2. A cut-off judged on the patients that chose it

2,000 trials per world for the cut-off search, 1,000 for the search that also tries 19 quantiles, 400 for the adjusted p-value (99 shuffles each). Share of trials with interaction p < 0.05:

| World | Fixed at 0.56 | Searched | Searched, 19 quantiles | Searched, new patients | Searched, p adjusted |
|---|---|---|---|---|---|
| marker means nothing | 5.2% | 31.9% | 47.7% | 4.4% | 3.8% |
| predictive, sharp boundary | 47.9% | 75.6% | 86.5% | 33.7% | 30.5% |
| predictive, gradual | 10.1% | 41.9% | 60.6% | 9.9% | 9.2% |

Share with p at or below 0.0098, the interaction p-value reported in the source study:

| World | Fixed at 0.56 | Searched | Searched, 19 quantiles | Searched, new patients |
|---|---|---|---|---|
| marker means nothing | 1.1% | 8.7% | 16.0% | 0.8% |
| predictive, sharp boundary | 24.2% | 48.4% | 60.3% | 14.9% |
| predictive, gradual | 2.9% | 16.0% | 26.5% | 2.3% |

Median ratio of hazard ratios when the search says "low score, more benefit" (Q75 only), and the chosen cut-off (5th to 95th percentile over all trials):

| World | Same patients | New patients | Chosen cut-off |
|---|---|---|---|
| marker means nothing | 0.59 | 1.02 | 0.45 to 0.59 |
| predictive, sharp boundary | 0.44 | 0.62 | 0.46 to 0.59 |
| predictive, gradual | 0.54 | 0.82 | 0.45 to 0.59 |

![Distribution of the apparent effect](fig_same_patients_twice.png)

![False alarms](fig_false_alarms.png)

## 3. Does resampling the same patients prove a cut-off?

300 trials per row. Each search was repeated on 200 bootstrap resamples, and checked with 20 x 5-fold cross-validation.

| World | Trials counted | Number | Resamples within 0.01 of the same cut-off, median (5th to 95th percentile) | Size of z, same patients | z, cross-validated | Cross-validated z below -1.96 |
|---|---|---|---|---|---|---|
| marker means nothing | any trial | 300 | 32% (15% to 56%) | 1.64 | -0.05 | 1% |
| marker means nothing | only trials with p <= 0.0098 and low is better | 300 | 52% (29% to 80%) | 2.86 | -2.25 | 68% |
| predictive, sharp boundary | any trial | 300 | 40% (20% to 75%) | 2.49 | -1.44 | 31% |
| predictive, sharp boundary | only trials with p <= 0.0098 and low is better | 300 | 48% (25% to 78%) | 3.12 | -2.28 | 70% |
| predictive, gradual | any trial | 300 | 32% (16% to 66%) | 1.82 | -0.58 | 10% |
| predictive, gradual | only trials with p <= 0.0098 and low is better | 300 | 48% (26% to 73%) | 2.98 | -2.17 | 63% |

## 4. Measurement error

Predictive world, cut-off locked at 0.56. The same 20,000 patients read by each assay. Power is from 1,000 trials of 221 patients.

| Error | Level | Called positive | Calls changed | Calls correct | Drug HR, positives | Drug HR, negatives | Power, interaction |
|---|---|---|---|---|---|---|---|
| reference | 300 cells, no error | 66% | 0% | 98% | 0.56 | 0.99 | 48% |
| stain strength (gain) | x 0.5 | 66% | 0% | 98% | 0.56 | 0.99 | 48% |
| stain strength (gain) | x 0.8 | 66% | 0% | 98% | 0.56 | 0.99 | 48% |
| stain strength (gain) | x 1.25 | 66% | 0% | 98% | 0.56 | 0.99 | 48% |
| stain strength (gain) | x 2.0 | 66% | 0% | 98% | 0.56 | 0.99 | 48% |
| background offset (OD) | +0.02 | 68% | 2% | 97% | 0.56 | 1.01 | 48% |
| background offset (OD) | +0.05 | 71% | 4% | 96% | 0.57 | 1.02 | 45% |
| background offset (OD) | +0.10 | 74% | 8% | 92% | 0.58 | 1.01 | 38% |
| background offset (OD) | +0.20 | 80% | 14% | 86% | 0.60 | 1.03 | 28% |
| membrane/cytoplasm mix-up | 5% | 69% | 3% | 97% | 0.56 | 1.01 | 46% |
| membrane/cytoplasm mix-up | 10% | 73% | 6% | 93% | 0.58 | 1.01 | 41% |
| membrane/cytoplasm mix-up | 20% | 81% | 15% | 85% | 0.61 | 1.04 | 26% |
| membrane/cytoplasm mix-up | 30% | 93% | 27% | 73% | 0.65 | 0.96 | 11% |
| noise per cell (OD) | SD 0.02 | 65% | 2% | 98% | 0.55 | 0.98 | 47% |
| noise per cell (OD) | SD 0.05 | 60% | 6% | 94% | 0.55 | 0.91 | 39% |
| noise per cell (OD) | SD 0.1 | 49% | 18% | 82% | 0.55 | 0.81 | 26% |
| tumor cells scored | 20 | 68% | 8% | 93% | 0.57 | 0.96 | 39% |
| tumor cells scored | 50 | 66% | 6% | 95% | 0.56 | 0.98 | 43% |
| tumor cells scored | 100 | 67% | 4% | 96% | 0.56 | 0.98 | 45% |
| section-to-section difference | SD 0.1 | 66% | 8% | 92% | 0.56 | 0.95 | 36% |
| section-to-section difference | SD 0.2 | 64% | 15% | 85% | 0.58 | 0.88 | 24% |
| section-to-section difference | SD 0.3 | 63% | 21% | 79% | 0.60 | 0.81 | 16% |

![Measurement error](fig_measurement_error.png)

## 5. Prevalence

Predictive world with an everyday mix of small lab errors, 600,000 patients per row. Events are for 80% power at a two-sided 5% level, to two figures.

| Truly positive | Called positive | Called positive who truly are | Drug HR, everyone | Drug HR, called positive | Events, everyone | Events, positives only |
|---|---|---|---|---|---|---|
| 10% | 12% | 71% | 0.93 | 0.65 | 6,600 | 170 |
| 20% | 22% | 78% | 0.88 | 0.62 | 1,800 | 140 |
| 30% | 32% | 82% | 0.82 | 0.61 | 840 | 130 |
| 44% | 45% | 87% | 0.76 | 0.59 | 400 | 110 |
| 55% | 55% | 90% | 0.71 | 0.58 | 270 | 110 |
| 66% | 66% | 93% | 0.67 | 0.57 | 200 | 100 |
| 80% | 79% | 96% | 0.62 | 0.57 | 140 | 97 |
| 90% | 89% | 98% | 0.58 | 0.56 | 110 | 92 |

## 6. Sample size

Drug HR 0.55 in true positives and 1 in true negatives. 1,000 trials per point.

**Perfect assay**

| Patients randomized | Drug works, everyone | Drug works, positives only | Interaction |
|---|---|---|---|
| 50 | 26% | 45% | 17% |
| 75 | 36% | 63% | 19% |
| 100 | 42% | 74% | 25% |
| 150 | 61% | 91% | 34% |
| 221 | 78% | 98% | 47% |
| 300 | 90% | 100% | 58% |
| 400 | 97% | 100% | 72% |
| 600 | 99% | 100% | 87% |
| 800 | 100% | 100% | 96% |

**Everyday assay error**

| Patients randomized | Drug works, everyone | Drug works, positives only | Interaction |
|---|---|---|---|
| 50 | 25% | 40% | 11% |
| 75 | 35% | 57% | 12% |
| 100 | 43% | 72% | 18% |
| 150 | 61% | 87% | 23% |
| 221 | 77% | 96% | 32% |
| 300 | 89% | 99% | 43% |
| 400 | 96% | 100% | 53% |
| 600 | 100% | 100% | 68% |
| 800 | 100% | 100% | 80% |

Formulas for 80% power: 88 events (108 patients, about 163 screened) to show the drug works in positives. 382 events (452 patients) to show that positives benefit more than negatives.

![Sample size](fig_sample_size.png)
