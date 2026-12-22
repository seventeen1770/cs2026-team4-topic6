"""Analyze Question 2 on the cleaned Team 4 Cleveland dataset.
Requires matplotlib and scipy. Run from the repository root:
    python3 scripts/analyze_q2.py data/cleveland_clean.csv results/q2
"""
import argparse
import csv
import math
import statistics as stats
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import t, ttest_ind

def main(source, out):
    groups = {0: [], 1: []}
    excluded = 0
    with source.open(newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            if not row["heart_disease"] or not row["thalach"]:
                excluded += 1
                continue
            label = int(row["heart_disease"])
            if label != int(int(row["num"]) > 0):
                raise ValueError("Derived label is inconsistent with num")
            groups[label].append(int(row["thalach"]))
    a, b = groups[0], groups[1]
    out.mkdir(parents=True, exist_ok=True)
    descriptions = ["No recorded disease", "Recorded disease"]
    with (out / "summary.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["group", "n", "mean_bpm", "sd_bpm", "median_bpm"])
        for label, group in zip(descriptions, [a,b]):
            w.writerow([label, len(group), f"{stats.mean(group):.6f}",
                        f"{stats.stdev(group):.6f}", f"{stats.median(group):.6f}"])
    delta = stats.mean(b)-stats.mean(a)
    va, vb = stats.variance(a)/len(a), stats.variance(b)/len(b)
    se = math.sqrt(va+vb)
    df = (va+vb)**2/(va**2/(len(a)-1)+vb**2/(len(b)-1))
    lo, hi = delta-t.ppf(.975, df)*se, delta+t.ppf(.975, df)*se
    test_stat, p = ttest_ind(b,a,equal_var=False)
    with (out / "welch.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["contrast", "difference_bpm", "ci95_lower_bpm", "ci95_upper_bpm",
                    "welch_t", "degrees_of_freedom", "two_sided_p", "excluded_rows"])
        w.writerow(["recorded disease minus no recorded disease", delta, lo, hi, test_stat, df, p, excluded])
    fig, ax = plt.subplots(figsize=(7.0,4.5), layout="constrained")
    bp = ax.boxplot([a,b], patch_artist=True, widths=.38,
                medianprops={"color":"#14273b", "linewidth":1.8},
                flierprops={"markersize":4, "markeredgecolor":"#5d6876"})
    for patch, color in zip(bp["boxes"], ["#8cc6c0","#edb489"]):
        patch.set_facecolor(color)
        patch.set_edgecolor("#435062")
    ax.set_xticks([1,2], [f"{name}\n(n = {len(group)})" for name,group in zip(descriptions,[a,b])])
    ax.set_ylabel("Maximum heart rate achieved (bpm)")
    ax.set_title("Maximum heart rate by recorded heart disease status")
    ax.grid(axis="y",alpha=.22)
    ax.spines[["top","right"]].set_visible(False)
    fig.savefig(out / "max_heart_rate.png", dpi=220)
    print(f"n={len(a)}+{len(b)}, excluded={excluded}; delta={delta:.5f}, CI=[{lo:.5f}, {hi:.5f}], t={test_stat:.5f}, df={df:.5f}, p={p:.8g}")

if __name__ == "__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("source", type=Path)
    ap.add_argument("output", type=Path)
    a=ap.parse_args()
    main(a.source,a.output)
