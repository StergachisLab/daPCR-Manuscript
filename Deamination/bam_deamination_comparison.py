#!/usr/bin/env python
"""
Recompute per-read DddA deamination rates directly from a DAF-QC-SMK aligned
BAM, without the chimera_cutoff / min_deamination_count strand-assignment
thresholds applied by DAF-QC-SMK's sequence_metrics.py.

For each read in the pipeline's detailed_seq_metrics.reads.tbl(.gz) table, the
read is re-fetched from the BAM and assigned to whichever of CT/GA has more
C->T or G->A mismatches (ties and reads with no such mismatches are left
unassigned and get no rate). The deamination rate is then computed as in
sequence_metrics.py (deaminated C or G positions / total C or G positions on
the called strand), with no minimum-count or cutoff requirement.

Only positions within the target region are counted: --primer-trim bases
(default 30) are excluded from each end of the region so primer sequence does
not contribute.

Usage:
    python bam_deamination_comparison.py \
        --bam results/{sample}/align/{sample}.mapped.reads.bam \
        --metrics-table results/{sample}/qc/reads/{sample}.detailed_seq_metrics.reads.tbl.gz \
        --output results/{sample}/qc/reads/{sample}.bam_deamination_comparison.tbl.gz \
        --primer-trim 30
"""
import argparse
import csv
import gzip
from collections import defaultdict

import pysam

DOUBLET_KEYS = ["AC", "CC", "GC", "TC", "OC"]
DOUBLET_DICT = {"GA": "TC", "GC": "GC", "GG": "CC", "GT": "AC"}


def open_maybe_gzip(path, mode="rt"):
    if path.endswith(".gz"):
        return gzip.open(path, mode)
    return open(path, mode)


def read_pipeline_table(path):
    """Group read names (and their pipeline-reported metrics) by target region."""
    regions = defaultdict(dict)
    with open_maybe_gzip(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            key = (row["chrom"], int(row["reg_start"]), int(row["reg_end"]))
            regions[key][row["read_name"]] = {
                "pipeline_strand": row["strand"],
                "pipeline_all_deam_rate": row.get("all_deam_rate", ""),
                "pipeline_total_count": row.get("total_count", ""),
                "pipeline_total_deam": row.get("total_deam", ""),
            }
    return regions


def unstranded_read_metrics(read, window_start, window_end):
    """
    Compute deamination metrics for a read without a chimera cutoff or minimum
    deamination count. Only reference positions within [window_start, window_end)
    (the target region with primer bases trimmed off) are counted. The strand
    direction (CT or GA) is whichever accumulates more C->T / G->A mismatches;
    ties or reads with no such mismatches are reported as "ambiguous" / "none"
    and get no rate.
    """
    seq = read.query_sequence
    pairs = read.get_aligned_pairs(matches_only=False, with_seq=True)
    pairs = [
        (q_pos, r_pos, r_base) for q_pos, r_pos, r_base in pairs
        if r_pos is None or window_start <= r_pos < window_end
    ]

    ct = 0
    ga = 0
    for q_pos, r_pos, r_base in pairs:
        if q_pos is None or r_pos is None:  # indel, ignore
            continue
        ref_base = r_base.upper()
        read_base = seq[q_pos]
        if read_base == ref_base:
            continue
        if ref_base == "C" and read_base == "T":
            ct += 1
        elif ref_base == "G" and read_base == "A":
            ga += 1

    if ct == 0 and ga == 0:
        strand = "none"
    elif ct == ga:
        strand = "ambiguous"
    elif ct > ga:
        strand = "CT"
    else:
        strand = "GA"

    if strand not in ("CT", "GA"):
        return strand, None, None

    doublets = {key: [0, 0] for key in DOUBLET_KEYS}
    for i, (q_pos, r_pos, r_base) in enumerate(pairs):
        if q_pos is None or r_pos is None:
            continue
        ref_base = r_base.upper()
        if ref_base != strand[0]:  # only count positions on the called strand
            continue
        read_base = seq[q_pos]

        if strand == "CT":
            prev_base = pairs[i - 1][2].upper() if i > 0 and pairs[i - 1][2] is not None else None
            doublet = (prev_base + ref_base) if prev_base is not None else "OC"
        else:
            next_base = pairs[i + 1][2].upper() if i + 1 < len(pairs) and pairs[i + 1][2] is not None else None
            doublet = DOUBLET_DICT[ref_base + next_base] if next_base is not None else "OC"

        doublets[doublet][0] += 1
        if read_base != ref_base and read_base == strand[1]:
            doublets[doublet][1] += 1

    total_count = sum(v[0] for v in doublets.values())
    total_deam = sum(v[1] for v in doublets.values())
    return strand, total_count, total_deam


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bam", required=True)
    parser.add_argument("--metrics-table", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument(
        "--primer-trim", type=int, default=30,
        help="Bases to exclude from each side of the target region (primers). Default: 30."
    )
    args = parser.parse_args()

    regions = read_pipeline_table(args.metrics_table)
    bam = pysam.AlignmentFile(args.bam, "rb")

    out_rows = []
    for (chrom, start, end), reads_of_interest in regions.items():
        window_start = start + args.primer_trim
        window_end = end - args.primer_trim
        if window_start >= window_end:
            raise ValueError(
                f"Region {chrom}:{start}-{end} is too short for a {args.primer_trim}bp primer trim on each side."
            )

        seen = set()
        for read in bam.fetch(chrom, start, end):
            if read.is_secondary or read.is_supplementary:
                continue
            if read.query_name not in reads_of_interest or read.query_name in seen:
                continue
            seen.add(read.query_name)

            bam_strand, bam_total_count, bam_total_deam = unstranded_read_metrics(read, window_start, window_end)
            bam_all_deam_rate = (
                bam_total_deam / bam_total_count if bam_total_count else None
            )

            row = dict(reads_of_interest[read.query_name])
            row.update({
                "read_name": read.query_name,
                "chrom": chrom,
                "reg_start": start,
                "reg_end": end,
                "bam_strand": bam_strand,
                "bam_total_count": bam_total_count if bam_total_count is not None else "",
                "bam_total_deam": bam_total_deam if bam_total_deam is not None else "",
                "bam_all_deam_rate": bam_all_deam_rate if bam_all_deam_rate is not None else "",
            })
            out_rows.append(row)

        for name in reads_of_interest.keys() - seen:
            row = dict(reads_of_interest[name])
            row.update({
                "read_name": name,
                "chrom": chrom,
                "reg_start": start,
                "reg_end": end,
                "bam_strand": "not_found_in_bam",
                "bam_total_count": "",
                "bam_total_deam": "",
                "bam_all_deam_rate": "",
            })
            out_rows.append(row)

    fieldnames = [
        "read_name", "chrom", "reg_start", "reg_end",
        "pipeline_strand", "pipeline_all_deam_rate", "pipeline_total_count", "pipeline_total_deam",
        "bam_strand", "bam_total_count", "bam_total_deam", "bam_all_deam_rate",
    ]
    with gzip.open(args.output, "wt") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(out_rows)

    print(f"Wrote {len(out_rows)} reads to {args.output}")


if __name__ == "__main__":
    main()
