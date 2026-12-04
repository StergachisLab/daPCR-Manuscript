#!/usr/bin/env python3
"""
Supplementary Figure 3b: theoretical sequencing depth required to observe at
least 3 or 5 ALT reads with 95% probability, as a function of VAF, with PIK3CA
patient samples overlaid at their ddPCR VAF and MinDup consensus depth.

The theoretical curve is the smallest depth n such that P(X >= k) >= 0.95 for
X ~ Binomial(n, VAF).

Inputs (from the Patient_PIK3CA analysis, in --input-dir):
    expt3_PIK3CA_patient_results.csv       daPCR and ddPCR VAFs for detected patient variants
    consensus_median_counts_by_region.tsv  MinDup consensus depth per sample and exon

Usage:
    python figS3b_depth_vs_vaf_theory.py --input-dir . --out-dir figures
"""
import argparse
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

MIN_DETECTION_PROB = 0.95
THRESHOLDS = (3, 5)
VAF_GRID = np.concatenate([np.array([0.5]), np.logspace(math.log10(0.45), math.log10(1e-4), 220)])

# Patient 1908108 (Ex9): not detected by daPCR, so it is not in
# expt3_PIK3CA_patient_results.csv. Plotted at its ddPCR VAF; depth is taken
# from consensus_median_counts_by_region.tsv like the other samples.
UNDETECTED_POINTS = [
    {"sample": "1908108", "Exon": "Ex9", "ddPCR_VAF": 0.0011},
]


def detection_probability(depth, vaf, min_alt):
    """P(X >= min_alt) for X ~ Binomial(depth, vaf)."""
    if depth < min_alt:
        return 0.0
    lower_tail = 0.0
    for k in range(min_alt):
        lower_tail += math.comb(depth, k) * (vaf ** k) * ((1.0 - vaf) ** (depth - k))
    return max(0.0, 1.0 - lower_tail)


def minimum_depth_for_detection(vaf, min_alt, target_prob):
    """Smallest depth with detection probability >= target_prob (binary search)."""
    low = max(min_alt, 1)
    high = low
    while detection_probability(high, vaf, min_alt) < target_prob:
        high *= 2
    while low < high:
        mid = (low + high) // 2
        if detection_probability(mid, vaf, min_alt) >= target_prob:
            high = mid
        else:
            low = mid + 1
    return low


def build_theory_curve():
    return pd.DataFrame(
        [
            {"VAF": float(vaf), "threshold": t, "min_depth": minimum_depth_for_detection(float(vaf), t, MIN_DETECTION_PROB)}
            for vaf in VAF_GRID
            for t in THRESHOLDS
        ]
    )


def load_patient_points(input_dir):
    results = pd.read_csv(input_dir / "expt3_PIK3CA_patient_results.csv")
    results = pd.concat([results, pd.DataFrame(UNDETECTED_POINTS)], ignore_index=True)
    depth = pd.read_csv(input_dir / "consensus_median_counts_by_region.tsv", sep="\t")

    results["sample_key"] = results["sample"].astype(str)
    results["Exon"] = results["Exon"].astype(str).map(lambda v: v if v.startswith("Ex") else f"Ex{v}")
    results["exon_key"] = results["Exon"].str.replace("Ex", "", regex=False)

    # Sample IDs in the depth table look like PS01339_2_v2106042.
    depth["sample_key"] = depth["sample"].astype(str).str.split("_").str[2]
    depth["exon_key"] = depth["exon"].astype(str).str.replace("Ex", "", regex=False)
    depth = depth[["sample_key", "exon_key", "MinDup_consensus"]].drop_duplicates(subset=["sample_key", "exon_key"])

    points = results.merge(depth, on=["sample_key", "exon_key"], how="left")
    points = points[["sample", "Exon", "ddPCR_VAF", "MinDup_consensus"]].rename(columns={"MinDup_consensus": "consensus_depth"})
    if points["consensus_depth"].isna().any():
        missing = points.loc[points["consensus_depth"].isna(), ["sample", "Exon"]].values.tolist()
        raise ValueError(f"No consensus depth found for {missing}")
    points["ddPCR_VAF_percent"] = points["ddPCR_VAF"] * 100.0
    points["consensus_depth"] = pd.to_numeric(points["consensus_depth"], errors="coerce")
    return points.sort_values(["ddPCR_VAF_percent", "consensus_depth", "sample"])


def plot_depth_vs_vaf(theory, points, out_path):
    fig, ax = plt.subplots(figsize=(9.2, 6.4))
    theory_styles = {
        3: {"color": "#c0392b", "label": "At least 3 alt observations"},
        5: {"color": "#8e44ad", "label": "At least 5 alt observations"},
    }
    for threshold in THRESHOLDS:
        sub = theory[theory["threshold"] == threshold].sort_values("VAF")
        ax.plot(
            sub["VAF"] * 100.0,
            sub["min_depth"],
            lw=2.2,
            color=theory_styles[threshold]["color"],
            label=f"Theory, {theory_styles[threshold]['label']}",
        )

    point_styles = {
        "Ex9": {"marker": "o", "label": "PIK3CA samples, Ex9"},
        "Ex20": {"marker": "s", "label": "PIK3CA samples, Ex20"},
        "1908108": {"marker": "D", "label": "1908108, Ex9, ddPCR 0.11%"},
    }
    labeled = set()
    for _, row in points.iterrows():
        undetected = str(row["sample"]) == "1908108"
        style = point_styles["1908108"] if undetected else point_styles[str(row["Exon"])]
        ax.scatter(
            row["ddPCR_VAF_percent"],
            row["consensus_depth"],
            s=86 if undetected else 64,
            marker=style["marker"],
            facecolors="#d7191c",
            edgecolors="white",
            linewidths=1.5 if undetected else 1.0,
            alpha=None if undetected else 0.95,
            zorder=6,
            label=style["label"] if style["label"] not in labeled else None,
        )
        labeled.add(style["label"])
        if undetected:
            ax.annotate(
                "1908108",
                (row["ddPCR_VAF_percent"], row["consensus_depth"]),
                xytext=(6, 6),
                textcoords="offset points",
                fontsize=8,
                color="#111111",
            )

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.01, 50)
    ax.set_xticks([0.01, 0.1, 1, 10, 50])
    ax.get_xaxis().set_major_formatter(plt.FuncFormatter(lambda x, _: f"{x:g}"))
    ax.set_xlabel("VAF (%)")
    ax.set_ylabel("Sequencing depth")
    ax.set_title("Sequencing depth required for detection (95% probability)")
    ax.grid(True, which="both", ls="--", alpha=0.25)
    ax.legend(frameon=False, ncol=2, fontsize=8, loc="upper right")
    fig.tight_layout()
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input-dir", type=Path, default=Path("."))
    parser.add_argument("--out-dir", type=Path, default=Path("figures"))
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    theory = build_theory_curve()
    points = load_patient_points(args.input_dir)
    plot_depth_vs_vaf(theory, points, args.out_dir / "theory_depth_curve_overlay_percent_with_pik3ca.pdf")


if __name__ == "__main__":
    main()
