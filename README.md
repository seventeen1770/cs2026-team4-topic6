# Team 4 - Topic 6: Heart Disease

## Questions

1. Does the prevalence of heart disease differ among patients with different types of chest pain?
2. Does the maximum heart rate achieved differ between patients with and without heart disease?
3. Is exercise-induced angina associated with heart disease?

## Data

The [`data/`](data/) directory contains the Topic 6 heart disease data from the UCI Machine Learning Repository. This project uses the **Heart Disease (Cleveland Clinic)** dataset.

- Size: 303 patients and 14 columns
- Column names and codes: [`data/heart-disease.names`](data/heart-disease.names)
- License: CC BY 4.0
- Source: [UCI Heart Disease dataset](https://archive.ics.uci.edu/static/public/45/heart+disease.zip)

## Reproduce the cleaned dataset and analyses

From the repository root, generate the cleaned CSV and reproduce all three analyses:

```sh
python scripts/clean_cleveland.py data/processed.cleveland.data data/cleveland_clean.csv
python analysis_q1.py
python3 scripts/analyze_q2.py data/cleveland_clean.csv results/q2
python3 scripts/analyze_q3.py data/cleveland_clean.csv results/q3
```

The cleaning retains all 303 records, preserves the original 14 fields, and adds a binary `heart_disease` field. See [DATA_CLEANING.md](DATA_CLEANING.md) for the cleaning rules, [Q1_REPORT.md](Q1_REPORT.md) for Q1, [the Q2 results](results/q2/README.md), and [the Q3 results](results/q3/README.md).

Q1 requires Matplotlib; Q2 and Q3 require SciPy and Matplotlib. Both original figures from `main` and the figures from `upark-updates` are retained:

- [Q2 figure from `upark-updates`](results/q2/max_heart_rate_upark.png)
- [Q3 figure from `upark-updates`](results/q3/exang_heart_disease_upark.png)
