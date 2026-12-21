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


def main(source, destination):
    # Prevent an output filename from overwriting the input if paths are misconfigured.
    outputs = ["summary.csv", "exang_heart_disease.png"]
    if source.resolve() in {(destination / name).resolve() for name in outputs}:
        raise ValueError("Choose an output directory that will not overwrite the input")
    table = read_table(source)
    groups, metrics = analyze(table)
    destination.mkdir(parents=True, exist_ok=True)
    write_csv(destination / "summary.csv", groups)
    plot_results(groups, destination)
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
