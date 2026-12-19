"""Analyze exercise-induced angina and recorded heart disease in Cleveland.

Requires SciPy and Matplotlib. From the repository root:
    python3 scripts/analyze_q3.py data/cleveland_clean.csv results/q3
"""

import argparse
import csv
import math
from pathlib import Path
from statistics import NormalDist

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
from scipy.stats import chi2_contingency, fisher_exact


Z95 = NormalDist().inv_cdf(0.975)


def read_table(source):
    """Validate the three relevant fields; fail rather than drop bad records."""
    table = [[0, 0], [0, 0]]  # Rows: exang 0/1; columns: heart_disease 0/1.
    with source.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        required = {"exang", "heart_disease", "num"}
        if not reader.fieldnames or not required.issubset(reader.fieldnames):
            raise ValueError(f"Input must contain these columns: {sorted(required)}")
        if len(set(reader.fieldnames)) != len(reader.fieldnames):
            raise ValueError("Input has duplicate column names")
        for line, row in enumerate(reader, 2):
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"CSV line {line}: wrong number of fields")
            values = {}
            for column, domain in (
                ("exang", {0, 1}),
                ("heart_disease", {0, 1}),
                ("num", {0, 1, 2, 3, 4}),
            ):
                token = row[column].strip()
                if token in {"", "?", "NA", "NaN"}:
                    raise ValueError(f"CSV line {line}: missing {column}")
                try:
                    value = int(token)
                except ValueError as error:
                    raise ValueError(f"CSV line {line}: invalid integer in {column}") from error
                if value not in domain:
                    raise ValueError(f"CSV line {line}: invalid category in {column}")
                values[column] = value
            if values["heart_disease"] != int(values["num"] > 0):
                raise ValueError(f"CSV line {line}: heart_disease disagrees with num")
            table[values["exang"]][values["heart_disease"]] += 1
    if any(count == 0 for row in table for count in row):
        raise ValueError("All four cells must be nonzero for the reported log-Wald OR interval")
    return table


def wilson_interval(successes, total):
    """Two-sided 95% Wilson score confidence interval for a proportion."""
    p = successes / total
    denominator = 1 + Z95**2 / total
    center = (p + Z95**2 / (2 * total)) / denominator
    half_width = Z95 * math.sqrt(p * (1 - p) / total + Z95**2 / (4 * total**2)) / denominator
    return center - half_width, center + half_width


def analyze(table):
    groups = []
    for exang, (absent, present) in enumerate(table):
        total = absent + present
        lower, upper = wilson_interval(present, total)
        groups.append({
            "exang": exang,
            "exercise_induced_angina": "Yes" if exang else "No",
            "no_recorded_disease": absent,
            "recorded_disease": present,
            "n": total,
            "disease_proportion": present / total,
            "wilson_ci95_lower": lower,
            "wilson_ci95_upper": upper,
        })
    chi2, chi2_p, dof, expected = chi2_contingency(table, correction=False)
    _, fisher_p = fisher_exact(table, alternative="two-sided")
    # Odds of disease for exang=1 divided by odds of disease for exang=0.
    d, c = table[0]
    b, a = table[1]
    odds_ratio = (a * d) / (b * c)
    log_se = math.sqrt(sum(1 / count for row in table for count in row))
    min_expected = float(expected.min())
    use_pearson = min_expected >= 5
    metrics = {
        "input_rows": sum(group["n"] for group in groups),
        "analyzed_rows": sum(group["n"] for group in groups),
        "excluded_rows": 0,
        "pearson_chi2": float(chi2),
        "degrees_of_freedom": int(dof),
        "pearson_p": float(chi2_p),
        "yates_correction": False,
        "minimum_expected_count": min_expected,
        "fisher_two_sided_p": float(fisher_p),
        "primary_test": "Pearson chi-square" if use_pearson else "Fisher exact (two-sided)",
        "primary_p": float(chi2_p if use_pearson else fisher_p),
        "alpha": 0.05,
        "odds_ratio_yes_vs_no": odds_ratio,
        "odds_ratio_ci95_lower": math.exp(math.log(odds_ratio) - Z95 * log_se),
        "odds_ratio_ci95_upper": math.exp(math.log(odds_ratio) + Z95 * log_se),
        "odds_ratio_ci_method": "log-Wald",
        "prevalence_difference_percentage_points": 100 * (
            groups[1]["disease_proportion"] - groups[0]["disease_proportion"]
        ),
        "bonferroni_p_for_three_questions": min(1.0, 3 * float(chi2_p if use_pearson else fisher_p)),
    }
    return groups, metrics


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def plot_results(groups, destination):
    navy, teal, orange = "#18354A", "#287D8E", "#B85C2E"
    fig, ax = plt.subplots(figsize=(6.6, 4.8), layout="constrained", facecolor="white")
    for i, (group, color) in enumerate(zip(groups, [teal, orange])):
        p = group["disease_proportion"] * 100
        ax.bar(i, p, width=0.50, color=color, zorder=3)
        ax.text(i, p + 2, f"{p:.1f}%", ha="center", color=navy, fontsize=14)
    ax.set_xticks([0, 1], ["Without exercise-induced\nangina", "With exercise-induced\nangina"])
    ax.set_xlabel("Exercise-induced angina status", fontsize=11, labelpad=10, color=navy)
    ax.set_xlim(-0.65, 1.65)
    ax.set_ylim(0, 100)
    ax.set_yticks(range(0, 101, 20))
    ax.yaxis.set_major_formatter(PercentFormatter(xmax=100, decimals=0))
    ax.set_ylabel("Recorded heart disease (%)", fontsize=11, labelpad=10, color=navy)
    ax.tick_params(axis="both", labelsize=10, colors=navy, length=0, pad=9)
    ax.grid(axis="y", color="#DDE5E9", linewidth=0.8, zorder=0)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["bottom", "left"]].set_color("#B5C3CC")
    fig.savefig(destination / "exang_heart_disease.png", dpi=220, facecolor="white")
    plt.close(fig)


def write_report(groups, m, destination):
    no, yes = groups
    table_rows = "\n".join(
        f"| {g['exercise_induced_angina']} | {g['no_recorded_disease']} | "
        f"{g['recorded_disease']} | {g['n']} | {100*g['disease_proportion']:.1f}% | "
        f"{100*g['wilson_ci95_lower']:.1f}% to {100*g['wilson_ci95_upper']:.1f}% |"
        for g in groups
    )
    evidence = (
        "There is statistical evidence of an association in this sample."
        if m["primary_p"] < m["alpha"] else
        "There is insufficient statistical evidence of an association in this sample."
    )
    direction = "higher" if m["prevalence_difference_percentage_points"] >= 0 else "lower"
    frequency_comparison = (
        "more common" if yes["disease_proportion"] > no["disease_proportion"]
        else "less common" if yes["disease_proportion"] < no["disease_proportion"]
        else "equally common"
    )
    expected_description = (
        "above the usual threshold of 5" if m["minimum_expected_count"] >= 5
        else "below the usual threshold of 5, so Fisher's exact test is primary"
    )
    adjusted_conclusion = (
        "still below 0.05" if m["bonferroni_p_for_three_questions"] < m["alpha"]
        else "not below 0.05"
    )
    report = f"""# Q3: Is exercise-induced angina associated with heart disease?

{evidence} Recorded heart disease was {frequency_comparison} among patients with exercise-induced angina:
**{100*yes['disease_proportion']:.1f}% versus {100*no['disease_proportion']:.1f}%**.
This is an observational analysis of existing records, not a randomized experiment.

![Recorded heart disease proportions by exercise-induced angina](exang_heart_disease.png)

## Data and definitions

We used [the cleaned Cleveland dataset](../../data/cleveland_clean.csv), derived from the
[UCI Heart Disease dataset](https://archive.ics.uci.edu/dataset/45/heart+disease).
`exang = 1` indicates exercise-induced angina; `exang = 0` indicates its absence.
`heart_disease = 1` means a recorded diagnosis (`num` = 1–4), while `heart_disease = 0`
corresponds to `num = 0`. The outcome reflects the dataset's angiographic disease definition;
it does not cover every form of heart disease.

All **{m['analyzed_rows']} records** were included; no rows were excluded. The analysis verifies
the required columns, valid category codes, no missing values in `exang`, `heart_disease`, or
`num`, and consistency of `heart_disease` with `num`. Missing `ca` or `thal` values do not
affect this question. Raw and cleaned input files are left unchanged.

## Results

| Exercise-induced angina | No recorded disease | Recorded disease | Total | Disease proportion | 95% Wilson CI |
|---|---:|---:|---:|---:|---:|
{table_rows}

The recorded disease proportion was **{abs(m['prevalence_difference_percentage_points']):.1f} percentage points {direction}**
in the angina group. These are proportions within this clinical sample, not estimates of
population-wide prevalence or future incidence.

### Hypothesis test and effect size

- **Null hypothesis:** exercise-induced angina and recorded heart disease are independent.
- **Alternative hypothesis:** the two variables are associated. The analysis does not assume a direction in advance.
- **Primary test:** {m['primary_test']}, with a significance level of 0.05.
  Pearson's chi-square is calculated without Yates' continuity correction. The smallest
  expected count is {m['minimum_expected_count']:.2f}, {expected_description}.
  If an input table has a smaller expected count, the script uses two-sided Fisher's exact test as primary instead.
- **Pearson result:** chi-square({m['degrees_of_freedom']}) = {m['pearson_chi2']:.2f}, p = {m['pearson_p']:.3e}.
- **Sensitivity check:** two-sided Fisher's exact p = {m['fisher_two_sided_p']:.3e}.
- **Sample odds ratio:** {m['odds_ratio_yes_vs_no']:.2f}; 95% log-Wald CI
  {m['odds_ratio_ci95_lower']:.2f} to {m['odds_ratio_ci95_upper']:.2f}, comparing angina present with absent.

At alpha = 0.05, {evidence[0].lower() + evidence[1:]}
The odds ratio describes the odds of an existing recorded diagnosis. It does **not** mean
the probability of disease, or the risk of developing disease, is {m['odds_ratio_yes_vs_no']:.2f} times greater.
The figure shows the observed disease proportions. Their 95% Wilson confidence intervals
are reported in the table above; the hypothesis test uses the full 2 x 2 table.

## Limitations

1. **Association, not causation.** These records do not establish temporal order or randomize
   angina status. The result cannot show that exercise-induced angina causes heart disease.
2. **Unadjusted comparison.** Age, sex, chest pain type, medications, and exercise-test factors
   could influence the observed relationship. No adjustment for these factors was made;
   confounding and independent predictive value have not been assessed.
3. **Limited generalizability.** This is a small, historical Cleveland clinical sample, not a
   random population sample. Selection and referral patterns may affect the association.
   Results may differ in other hospitals, populations, or contemporary practice.
4. **Simplified measurement.** Angina is recorded as yes/no, and diagnosis codes 1–4 are
   collapsed into one group. Symptom intensity and distinctions among diagnosis codes are
   not analyzed. Diagnostic and symptom-recording errors cannot be ruled out from these files.
5. **Not a standalone diagnostic rule.** {yes['no_recorded_disease']} of {yes['n']} patients with angina had no
   recorded disease, while {no['recorded_disease']} of {no['n']} without angina had recorded disease.
   Neither symptom status establishes or excludes a diagnosis, and there is no external validation here.
6. **Inference assumptions and multiple questions.** Tests and intervals assume independent
   patient observations; selection bias and systematic measurement errors are not represented
   by the intervals. Q3 is one of three planned questions. The primary p-value is unadjusted;
   a conservative Bonferroni adjustment for three primary tests gives
   p = {m['bonferroni_p_for_three_questions']:.3e}, {adjusted_conclusion}.

## Reproduce

Run from the repository root with SciPy and Matplotlib installed:

```sh
python3 scripts/analyze_q3.py data/cleveland_clean.csv results/q3
```

This regenerates this report, `summary.csv`, and the PNG figure.
The script validates all input before writing results and stops on missing or invalid
Q3 fields. It does not impute values, drop records, or modify the input.
The reported log-Wald odds-ratio interval requires four nonzero table cells; the script
stops if any cell is zero instead of adding an undisclosed correction.

Methods reference: SciPy documentation for
[Pearson's chi-square test](https://docs.scipy.org/doc/scipy-1.11.4/reference/generated/scipy.stats.chi2_contingency.html)
and [Fisher's exact test](https://docs.scipy.org/doc/scipy-1.11.4/reference/generated/scipy.stats.fisher_exact.html).

**AI use:** ChatGPT assisted with the analysis script, statistical checks, visualization,
and drafting the interpretation and limitations. See [AI_USAGE.md](../../AI_USAGE.md).
"""
    (destination / "README.md").write_text(report, encoding="utf-8")


def main(source, destination):
    # Prevent an output filename from overwriting the input if paths are misconfigured.
    outputs = ["README.md", "summary.csv", "exang_heart_disease.png"]
    if source.resolve() in {(destination / name).resolve() for name in outputs}:
        raise ValueError("Choose an output directory that will not overwrite the input")
    table = read_table(source)
    groups, metrics = analyze(table)
    destination.mkdir(parents=True, exist_ok=True)
    write_csv(destination / "summary.csv", groups)
    plot_results(groups, destination)
    write_report(groups, metrics, destination)
    print(f"n={metrics['analyzed_rows']}; table={table}")
    print(f"{metrics['primary_test']}: p={metrics['primary_p']:.6g}; "
          f"OR={metrics['odds_ratio_yes_vs_no']:.4f} "
          f"(95% CI {metrics['odds_ratio_ci95_lower']:.4f} to {metrics['odds_ratio_ci95_upper']:.4f})")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    main(args.source, args.output)
