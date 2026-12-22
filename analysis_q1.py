"""Analyze heart-disease prevalence by chest-pain type in the Cleveland dataset."""

import csv
import math
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter


ROOT_DIR = Path(__file__).resolve().parent
DATA_PATH = ROOT_DIR / "data" / "cleveland_clean.csv"
OUTPUT_DIR = ROOT_DIR / "results" / "q1"
SUMMARY_PATH = OUTPUT_DIR / "summary.csv"
FIGURE_PATH = OUTPUT_DIR / "prevalence_by_chest_pain.png"
CHEST_PAIN_TYPES = {
    1: "Typical angina",
    2: "Atypical angina",
    3: "Non-anginal pain",
    4: "Asymptomatic",
}
Z_95 = 1.959963984540054


def wilson_interval(successes: int, total: int) -> tuple[float, float]:
    """Return a two-sided 95% Wilson score interval for a proportion."""
    proportion = successes / total
    z_squared = Z_95**2
    denominator = 1 + z_squared / total
    center = (proportion + z_squared / (2 * total)) / denominator
    margin = (
        Z_95
        * math.sqrt(
            proportion * (1 - proportion) / total
            + z_squared / (4 * total**2)
        )
        / denominator
    )
    return center - margin, center + margin


def chi_square_survival_df3(statistic: float) -> float:
    """Return P(Chi-square with 3 df >= statistic)."""
    root = math.sqrt(statistic / 2)
    return math.erfc(root) + math.sqrt(2 * statistic / math.pi) * math.exp(
        -statistic / 2
    )


def save_outputs(
    summary: list[tuple[int, str, int, int, float, float, float]],
) -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    with SUMMARY_PATH.open("w", newline="", encoding="utf-8") as summary_file:
        writer = csv.writer(summary_file, lineterminator="\n")
        writer.writerow(
            [
                "chest_pain_code",
                "chest_pain_type",
                "heart_disease_cases",
                "total_patients",
                "prevalence",
                "ci95_lower",
                "ci95_upper",
            ]
        )
        for code, label, cases, total, prevalence, lower, upper in summary:
            writer.writerow(
                [
                    code,
                    label,
                    cases,
                    total,
                    f"{prevalence:.6f}",
                    f"{lower:.6f}",
                    f"{upper:.6f}",
                ]
            )

    labels = [row[1] for row in summary]
    prevalences = [row[4] for row in summary]
    lower_errors = [row[4] - row[5] for row in summary]
    upper_errors = [row[6] - row[4] for row in summary]
    positions = list(range(len(summary)))
    colors = ["#8cc6c0", "#9eb8d3", "#edb489", "#d98a8a"]

    fig, ax = plt.subplots(figsize=(8, 5), layout="constrained")
    bars = ax.bar(
        positions,
        prevalences,
        color=colors,
        edgecolor="#435062",
        zorder=2,
    )
    ax.errorbar(
        positions,
        prevalences,
        yerr=[lower_errors, upper_errors],
        fmt="none",
        ecolor="#14273b",
        capsize=5,
        linewidth=1.4,
        zorder=3,
    )
    for bar, row in zip(bars, summary):
        _, _, cases, total, prevalence, _, upper = row
        ax.annotate(
            f"{prevalence:.1%} ({cases}/{total})",
            xy=(bar.get_x() + bar.get_width() / 2, upper),
            xytext=(0, 5),
            textcoords="offset points",
            ha="center",
            va="bottom",
            fontsize=9,
        )

    ax.set_xticks(positions, labels)
    ax.set_ylim(0, 1)
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.set_xlabel("Chest-pain type")
    ax.set_ylabel("Heart-disease prevalence")
    ax.set_title("Heart-disease prevalence by chest-pain type")
    ax.set_axisbelow(True)
    ax.grid(axis="y", alpha=0.22)
    ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(FIGURE_PATH, dpi=220, facecolor="white")
    plt.close(fig)


def main() -> None:
    counts: dict[int, list[int]] = defaultdict(lambda: [0, 0])
    used_rows = 0
    excluded_rows = 0

    with DATA_PATH.open(newline="", encoding="utf-8-sig") as data_file:
        reader = csv.DictReader(data_file)
        required_columns = {"cp", "num", "heart_disease"}
        if not reader.fieldnames or not required_columns.issubset(reader.fieldnames):
            raise ValueError(f"Input must contain these columns: {sorted(required_columns)}")

        for row_number, row in enumerate(reader, start=2):
            if None in row:
                raise ValueError(f"Unexpected extra fields on row {row_number}")
            chest_pain = (row["cp"] or "").strip()
            disease_severity = (row["num"] or "").strip()
            if chest_pain in {"", "?"} or disease_severity in {"", "?"}:
                excluded_rows += 1
                continue

            chest_pain_code = int(float(chest_pain))
            severity = int(float(disease_severity))
            derived_outcome = (row["heart_disease"] or "").strip()
            if derived_outcome != str(int(severity > 0)):
                raise ValueError(f"Inconsistent heart-disease label on row {row_number}")
            if chest_pain_code not in CHEST_PAIN_TYPES:
                raise ValueError(
                    f"Unexpected chest-pain code {chest_pain_code} on row {row_number}"
                )
            if severity not in range(5):
                raise ValueError(
                    f"Unexpected disease-severity code {severity} on row {row_number}"
                )

            has_heart_disease = int(severity > 0)
            counts[chest_pain_code][has_heart_disease] += 1
            used_rows += 1

    if set(counts) != set(CHEST_PAIN_TYPES):
        raise ValueError("Expected observations for all four chest-pain types")

    disease_totals = [
        sum(group_counts[outcome] for group_counts in counts.values())
        for outcome in (0, 1)
    ]
    chi_square = 0.0
    minimum_expected = math.inf
    for group_counts in counts.values():
        group_total = sum(group_counts)
        for outcome in (0, 1):
            expected = group_total * disease_totals[outcome] / used_rows
            minimum_expected = min(minimum_expected, expected)
            chi_square += (group_counts[outcome] - expected) ** 2 / expected

    degrees_of_freedom = (len(CHEST_PAIN_TYPES) - 1) * (2 - 1)
    p_value = chi_square_survival_df3(chi_square)

    summary = []
    for code, label in CHEST_PAIN_TYPES.items():
        no_disease, disease = counts[code]
        group_total = no_disease + disease
        lower, upper = wilson_interval(disease, group_total)
        summary.append(
            (
                code,
                label,
                disease,
                group_total,
                disease / group_total,
                lower,
                upper,
            )
        )

    save_outputs(summary)

    print("Q1: Heart-disease prevalence by chest-pain type")
    print(f"Source: {DATA_PATH.name}; observations analyzed: {used_rows}; excluded: {excluded_rows}")
    print("Heart disease is defined as Cleveland outcome (num) > 0.")
    print()
    print(f"{'Code':>4}  {'Chest-pain type':<20} {'Cases':>8} {'Prevalence (95% Wilson CI)':>30}")
    for code, label, disease, group_total, prevalence, lower, upper in summary:
        print(
            f"{code:>4}  {label:<20} {disease:>3}/{group_total:<4} "
            f"{prevalence:>6.1%} ({lower:.1%}-{upper:.1%})"
        )

    print()
    print(
        "Pearson chi-square test of independence: "
        f"chi2({degrees_of_freedom}) = {chi_square:.3f}, p = {p_value:.4g}"
    )
    print(f"Minimum expected cell count: {minimum_expected:.2f}")
    if p_value < 0.05:
        print("At alpha = 0.05, prevalence differs across at least some chest-pain types.")
    else:
        print("At alpha = 0.05, there is insufficient evidence of prevalence differences.")
    print("This is an unadjusted association in the Cleveland sample, not a causal result.")
    print(f"Summary saved to: {SUMMARY_PATH.relative_to(ROOT_DIR)}")
    print(f"Figure saved to: {FIGURE_PATH.relative_to(ROOT_DIR)}")


if __name__ == "__main__":
    main()
