# Q3: Is exercise-induced angina associated with heart disease?

There is statistical evidence of an association in this sample. Recorded heart disease was more common among patients with exercise-induced angina:
**76.8% versus 30.9%**.


![Recorded heart disease proportions by exercise-induced angina](exang_heart_disease.png)

## Data and definitions

I used [the cleaned Cleveland dataset](../../data/cleveland_clean.csv), derived from the
[UCI Heart Disease dataset](https://archive.ics.uci.edu/dataset/45/heart+disease).
`exang = 1` indicates exercise-induced angina; `exang = 0` indicates its absence.
`heart_disease = 1` means a recorded diagnosis (`num` = 1–4), while `heart_disease = 0`
corresponds to `num = 0`. 

All **303 records** were included; no rows were excluded.

## Results

| Exercise-induced angina | No recorded disease | Recorded disease | Total | Disease proportion | 95% Wilson CI |
|---|---:|---:|---:|---:|---:|
| No | 141 | 63 | 204 | 30.9% | 24.9% to 37.5% |
| Yes | 23 | 76 | 99 | 76.8% | 67.5% to 84.0% |

The recorded disease proportion was **45.9 percentage points higher**
in the angina group.

## Limitations

1. This observational study shows an association, not causation.
2. Other factors, such as age, sex, and medical history, were not controlled.
3. The dataset contains 303 patients from a historical Cleveland clinical sample, so the results may not apply to other populations.
4. Exercise-induced angina and heart disease were simplified into binary categories, which may lose some detail.
5. These results should not be used alone to diagnose heart disease.

## Reproduce

Run from the repository root with SciPy and Matplotlib installed:

```sh
python3 scripts/analyze_q3.py data/cleveland_clean.csv results/q3
```
