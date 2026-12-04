#!/usr/bin/env python3
"""
Supplementary Figure 3a: called variants in one patient sample ranked by the
number of perfect supporting consensus reads (bars), with total supporting
consensus reads (line) and the original minDup3 ALT count for variants also
called at minDup3 (diamonds, right axis). The focus variant is highlighted.

Inputs:
    --summary        output of perfect_consensus_support.py
    --mindup3-calls  all_patient_calls.csv from 02_identify_putative_variants.py (min_dups = 3)

Usage:
    python figS3a_ranked_perfect_support.py \
        --summary PS01338_minDup2_perfect_consensus_summary.tsv \
        --mindup3-calls all_patient_calls.csv --sample PS01338_1_1908108 --out-dir figures
"""
import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt


def load_rows(summary_path):
    rows = []
    with open(summary_path) as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            row['position'] = int(row['position'])
            row['total_supporting_consensus'] = int(row['total_supporting_consensus'])
            row['perfect_supporting_consensus'] = int(row['perfect_supporting_consensus'])
            rows.append(row)
    rows.sort(key=lambda r: (r['position'], r['alt_base']))
    return rows


def load_mindup3_counts(calls_path, sample):
    counts = {}
    with open(calls_path) as handle:
        for row in csv.DictReader(handle):
            if row['Sample'] == sample:
                counts[(int(row['position']), row['SECOND_raw'])] = int(row['obs2_raw'])
    return counts


def plot_ranked_perfect_counts(rows, min_dup3_counts, focus_pos, sample_label, out_path):
    ranked = sorted(rows, key=lambda r: (-r['perfect_supporting_consensus'], -r['total_supporting_consensus'], r['position']))
    x = list(range(len(ranked)))
    perfects = [r['perfect_supporting_consensus'] for r in ranked]
    totals = [r['total_supporting_consensus'] for r in ranked]

    focus_idx = next(i for i, row in enumerate(ranked) if row['position'] == focus_pos)
    focus = ranked[focus_idx]

    fig, ax = plt.subplots(figsize=(14, 6.5), constrained_layout=True)
    ax.bar(x, perfects, color='#7fa882', edgecolor='none', label='Perfect supporting consensus')
    ax.plot(x, totals, color='#355f8c', linewidth=1.6, alpha=0.9, label='Total supporting consensus')

    min_dup3_x = []
    min_dup3_y = []
    for idx, row in enumerate(ranked):
        key = (row['position'], row['alt_base'])
        if key in min_dup3_counts:
            min_dup3_x.append(idx)
            min_dup3_y.append(min_dup3_counts[key])

    axb = ax.twinx()
    axb.scatter(min_dup3_x, min_dup3_y, color='#c57b00', marker='D', s=24, alpha=0.9,
                label='Original minDup3 obs2_raw', zorder=6)
    axb.set_ylabel('minDup3 obs2_raw count', color='#8a5600')
    axb.tick_params(axis='y', colors='#8a5600')
    axb.grid(False)

    ax.scatter([focus_idx], [focus['perfect_supporting_consensus']], color='#d62728', s=34, zorder=6)
    ax.scatter([focus_idx], [focus['total_supporting_consensus']], color='#d62728', s=34, zorder=6)
    ax.axvline(focus_idx, color='#d62728', linestyle='--', linewidth=1.4, alpha=0.85)
    ax.annotate(
        f"chr3:{focus_pos}\nperfect={focus['perfect_supporting_consensus']}\ntotal={focus['total_supporting_consensus']}",
        xy=(focus_idx, focus['total_supporting_consensus']),
        xytext=(12, 8),
        textcoords='offset points',
        fontsize=10,
        bbox=dict(boxstyle='round,pad=0.25', fc='white', ec='#d62728', alpha=0.95),
        arrowprops=dict(arrowstyle='->', color='#d62728', lw=1.1),
    )

    ax.set_title(f'{sample_label} minDup2 variant calls')
    ax.set_ylabel('Consensus count')
    ax.set_xlabel('Variants ordered by perfect supporting consensus (descending)')
    ax.grid(axis='y', alpha=0.22)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = axb.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, frameon=False, loc='upper left')

    for spine_ax in (ax, axb):
        spine_ax.spines['top'].set_visible(False)
        spine_ax.spines['right'].set_visible(False)

    fig.savefig(out_path)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--summary', type=Path, required=True)
    parser.add_argument('--mindup3-calls', type=Path, required=True)
    parser.add_argument('--sample', default='PS01338_1_1908108')
    parser.add_argument('--focus-pos', type=int, default=179218303, help='Variant to highlight (chr3 position)')
    parser.add_argument('--out-dir', type=Path, default=Path('figures'))
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    rows = load_rows(args.summary)
    min_dup3_counts = load_mindup3_counts(args.mindup3_calls, args.sample)
    sample_label = args.sample.split('_')[0]
    plot_ranked_perfect_counts(
        rows, min_dup3_counts, args.focus_pos, sample_label,
        args.out_dir / f'{sample_label}_minDup2_perfect_consensus_summary_ranked_perfect_counts.pdf',
    )


if __name__ == '__main__':
    main()
