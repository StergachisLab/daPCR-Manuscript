"""
Sample-mixing experiment summary plots.

Supplementary Figure 2b (right): weighted_duplicate_share_summary.pdf
    Percent of raw, on-target, and minimum-deamination (MinDA) reads that fall in
    duplicate groups of at least 3 reads (i.e. contribute to MinDup3 consensus
    reads), across all libraries.
Supplementary Figure 2c: chr3_179233006_locus_summary.pdf
    ALT-supporting read count and VAF at chr3:179233006 (Ex20, 10K library) for
    raw aligned reads, consensus reads, and MinDup3 consensus reads.

Inputs (in --input-dir), produced by the Sample_Mixing scripts:
    read_count_stats.tsv                                   (07_read_count_metrics.py)
    duplicate_read_counts.csv                              (04_extract_duplicate_rates.py)
    titration_all_positions_top2_variants_rawAligned.tsv   (03_quantify_titration_VAF.py)
    titration_all_positions_top2_variants.tsv              (03_quantify_titration_VAF.py)
    titration_all_positions_top2_variants_minDup-3.tsv     (03_quantify_titration_VAF.py)

Usage:
    python figS2bc_duplicate_share_and_locus_summary.py --input-dir . --out-dir figures
"""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import pandas as pd

STAGE_FILES = {
    "Raw aligned": "titration_all_positions_top2_variants_rawAligned.tsv",
    "Consensus": "titration_all_positions_top2_variants.tsv",
    "MinDup3": "titration_all_positions_top2_variants_minDup-3.tsv",
}

LOCUS_CHROM = "chr3"
LOCUS_POS = 179233006
LOCUS_REGION = "Ex20"
LOCUS_MIX = "10K"


def to_numeric(series):
    return pd.to_numeric(series, errors="coerce").fillna(0)


def plot_weighted_duplicate_share(input_dir, out_dir):
    read_counts = pd.read_csv(input_dir / "read_count_stats.tsv", sep="\t")
    duplicates = pd.read_csv(input_dir / "duplicate_read_counts.csv", low_memory=False)

    # Raw reads belonging to duplicate groups of at least 3 reads (MinDup3).
    group_size = to_numeric(duplicates["Duplicates"])
    dup_reads = group_size.where(group_size >= 3, 0).sum()

    totals = {
        "Raw": to_numeric(read_counts["Raw"]).sum(),
        "Target": to_numeric(read_counts["Target"]).sum(),
        "MinDA": to_numeric(read_counts["MinDA"]).sum(),
    }
    labels = list(totals)
    values = [dup_reads / totals[label] * 100.0 for label in labels]
    colors = ["#2c7fb8", "#41ab5d", "#d95f0e"]

    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    bars = ax.bar(labels, values, color=colors, width=0.62)
    ax.set_ylabel("Weighted duplicate-share (%)")
    ax.set_title("Raw reads used to generate MinDup3 reads")
    ax.set_ylim(0, max(values) * 1.2)
    ax.grid(axis="y", alpha=0.25, linestyle="--")

    for bar, value in zip(bars, values):
        ax.text(
            bar.get_x() + bar.get_width() / 2,
            bar.get_height() + max(values) * 0.02,
            f"{value:.2f}%",
            ha="center",
            va="bottom",
            fontsize=9,
        )

    ax.text(
        0.02,
        0.98,
        f"Overall raw-read share: {values[0]:.2f}%\n"
        f"{dup_reads:,.0f} of {totals['Raw']:,.0f} raw reads",
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=9,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#cccccc", alpha=0.95),
    )

    fig.tight_layout()
    fig.savefig(out_dir / "weighted_duplicate_share_summary.pdf", bbox_inches="tight")
    plt.close(fig)


def summarize_locus(input_dir):
    rows = []
    for stage, filename in STAGE_FILES.items():
        df = pd.read_csv(input_dir / filename, sep="\t", low_memory=False)
        locus = df[
            (df["chrom"].astype(str) == LOCUS_CHROM)
            & (pd.to_numeric(df["position"], errors="coerce") == LOCUS_POS)
            & (df["REGION"].astype(str) == LOCUS_REGION)
            & (df["MIX"].astype(str) == LOCUS_MIX)
        ]
        if len(locus) != 1:
            raise ValueError(f"Expected one row for {LOCUS_CHROM}:{LOCUS_POS} {LOCUS_REGION} {LOCUS_MIX} in {filename}")
        row = locus.iloc[0]
        support = float(to_numeric(pd.Series([row["obs2"]])).iloc[0])
        depth = float(to_numeric(pd.Series([row["total_valid_basecalls"]])).iloc[0])
        rows.append({"stage": stage, "support_count": support, "vaf": support / depth if depth > 0 else float("nan")})
    return pd.DataFrame(rows)


def plot_locus_summary(input_dir, out_dir):
    locus_summary = summarize_locus(input_dir)
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.8))

    axes[0].bar(locus_summary["stage"], locus_summary["support_count"], color="#3182bd")
    axes[0].set_ylabel("Consensus-read variant count")
    axes[0].set_title(f"chr3:{LOCUS_POS} variant-supporting reads")
    axes[0].grid(axis="y", alpha=0.25, linestyle="--")

    axes[1].bar(locus_summary["stage"], locus_summary["vaf"] * 100.0, color="#9e9ac8")
    axes[1].set_ylabel("Variant allele fraction (%)")
    axes[1].set_title(f"chr3:{LOCUS_POS} VAF")
    axes[1].grid(axis="y", alpha=0.25, linestyle="--")

    fig.tight_layout()
    fig.savefig(out_dir / "chr3_179233006_locus_summary.pdf", bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input-dir", type=Path, default=Path("."))
    parser.add_argument("--out-dir", type=Path, default=Path("figures"))
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    plot_weighted_duplicate_share(args.input_dir, args.out_dir)
    plot_locus_summary(args.input_dir, args.out_dir)


if __name__ == "__main__":
    main()
