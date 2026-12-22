# Team 4 — Cleveland data cleaning

Input: [repository source](https://github.com/seventeen1770/cs2026-team4-topic6/blob/main/data/processed.cleveland.data), from the [UCI Heart Disease dataset](https://doi.org/10.24432/C52P4X) (CC BY 4.0; Janosi, Steinbrunn, Pfisterer, and Detrano).

- Retain all 303 records in source order and keep all 14 original fields. Add a header and a derived binary `heart_disease` column: 0 when `num = 0`, 1 when `num > 0`. Preserve the original `num`.
- Write missing source markers as empty CSV fields, not zeros. Missingness: `ca` (4), `thal` (2). No imputation, global row removal, or recoding of categorical values. In particular, `cp` is retained as a numeric code.
- `cp`, `thalach`, `exang`, and `num` have no missing entries. All 303 records are available for each of the three planned analyses. Use analysis-specific missing-value handling for any additional variables.
- To reproduce from the repository root after placing the script in `scripts/`:

```sh
python3 scripts/clean_cleveland.py data/processed.cleveland.data data/cleveland_clean.csv
```

Copy the included files into a feature branch and request teammate review. The raw file is not included in this bundle because it already exists in the repository.
