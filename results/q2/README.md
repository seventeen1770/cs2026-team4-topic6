# Question 2: Maximum heart rate by heart disease status

![Box plot of maximum heart rate by recorded disease status](max_heart_rate.png)

**Question.** Does the maximum heart rate achieved differ between patients with and without recorded heart disease?

**Methods.** We used the [UCI Cleveland Heart Disease dataset](https://doi.org/10.24432/C52P4X). Maximum heart rate achieved was taken from `thalach`. We used the original diagnosis code `num` to group patients: 0 was classified as no recorded disease and 1–4 as recorded disease. Neither field was missing in any of the 303 records. We compared means using a two-sided Welch t-test, which does not assume equal group variances.

| Recorded heart disease | n | Mean (bpm) | SD (bpm) | Median (bpm) |
|---|---:|---:|---:|---:|
| No | 164 | 158.38 | 19.20 | 161 |
| Yes | 139 | 139.26 | 22.59 | 142 |

**Result.** In this sample, the recorded-disease group achieved a mean maximum heart rate **19.12 bpm lower** than the no-recorded-disease group (disease minus no disease: −19.12 bpm; 95% CI −23.91 to −14.33; Welch t(272.27) = −7.86, p = 9.11 × 10⁻¹⁴). The distributions overlap, and the difference is unadjusted. These data do not establish causation or a diagnostic threshold.

**Reproduce from the repository root** (Python with SciPy and Matplotlib):

```sh
python3 scripts/analyze_q2.py data/cleveland_clean.csv results/q2
```

**AI use.** ChatGPT assisted in drafting the data-cleaning and analysis scripts, running checks, preparing the figure, and drafting this interpretation. The included scripts and summaries document the transformations and computations for teammate review.
