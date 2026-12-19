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

## Reproduce the cleaned dataset

From the repository root, run:

```sh
python3 scripts/clean_cleveland.py data/processed.cleveland.data data/cleveland_clean.csv
```

The cleaned CSV retains all 303 records. See [DATA_CLEANING.md](DATA_CLEANING.md) for the cleaning rules and [the Q2 results](results/q2/README.md) for the analysis and its reproduction steps.

## Q3: Exercise-induced angina and heart disease

See [the Q3 analysis](results/q3/README.md) for a visualization and statistical results. Reproduce it from the repository root:

```sh
python3 scripts/analyze_q3.py data/cleveland_clean.csv results/q3
```
