#!/usr/bin/env python3
"""
Count "perfect" consensus-read support for each variant called in one patient
sample (minDup2 calls; input for Supplementary Figure 3a).

For each called variant, every ALT-supporting consensus read that passes the
minDup2 consensus-read filters used by 01_quantify_patient_basecalls.py
(primary alignment, spans the amplicon within 2 x MIN_DIST of each end,
dc >= MIN_DUPS) is traced back to the raw reads in its duplicate group. A
consensus read is "perfect" if every raw read in its group carries the ALT base.

Inputs (from the patient pipeline, for one sample):
    <data-dir>/<sample>_pbdup_{TOP,BOTTOM}.consensus_aligned.bam   consensus reads
    <data-dir>/<sample>_daPCR.hg38.fa_aligned_{TOP,BOTTOM}.bam     raw reads
    <data-dir>/<sample>_duplicates_{TOP,BOTTOM}.fa                  duplicate-group membership (du tag)
    --calls        variant calls from 02_identify_putative_variants.py run with min_dups = 2
    --regions-bed  PIK3CA amplicon regions

Output: TSV with one row per called variant (total and perfect supporting
consensus reads, and per-read details).

Requires samtools on PATH.

Usage:
    python perfect_consensus_support.py \
        --data-dir data/PS01338_1_1908108 --sample PS01338_1_1908108 \
        --calls all_patient_calls_minDup-2.csv --regions-bed PIK3CA_regions.bed \
        --output PS01338_minDup2_perfect_consensus_summary.tsv
"""
import argparse
import csv
import re
import subprocess
from bisect import bisect_left
from collections import defaultdict
from pathlib import Path

import pysam

CIGAR_RE = re.compile(r'(\d+)([MIDNSHP=X])')
MIN_DIST = 30
MIN_DUPS = 2
CHROM = 'chr3'


def parse_header(header):
    parts = header.split()
    qname = parts[0]
    tags = {}
    for token in parts[1:]:
        if token.count(':') >= 2:
            key, _typ, value = token.split(':', 2)
            tags[key] = value
    return qname, tags


def load_calls(calls_path, sample):
    with open(calls_path) as handle:
        return [row for row in csv.DictReader(handle) if row['Sample'] == sample]


def load_regions(bed_path):
    regions = []
    with open(bed_path) as handle:
        for chrom, start, end, *_rest in csv.reader(handle, delimiter='\t'):
            regions.append((chrom, int(start), int(end)))
    return regions


def region_for_positions(calls, regions):
    by_pos = {}
    for row in calls:
        pos = int(row['position'])
        for chrom, start, end in regions:
            if start < pos <= end:
                by_pos[pos] = (chrom, start, end)
                break
        if pos not in by_pos:
            raise RuntimeError(f'No target region found for position {pos}')
    return by_pos


def load_group_members(dup_fa):
    """Map each duplicate-group representative (du tag) to the read names in the group."""
    groups = defaultdict(set)
    with open(dup_fa) as handle:
        for line in handle:
            if not line.startswith('>'):
                continue
            qname, tags = parse_header(line[1:].strip())
            du = tags.get('du')
            if du:
                groups[du].add(qname)
    for du in list(groups):
        groups[du].add(du)
    return groups


def bases_for_targets(pos1, cigar, seq, targets_sorted):
    """Return {1-based reference position: read base} for target positions covered by an alignment."""
    out = {}
    r = pos1
    q = 0
    for length_s, op in CIGAR_RE.findall(cigar):
        length = int(length_s)
        if op in ('M', '=', 'X'):
            seg_start = r
            seg_end_excl = r + length
            i = bisect_left(targets_sorted, seg_start)
            while i < len(targets_sorted):
                p = targets_sorted[i]
                if p >= seg_end_excl:
                    break
                out[p] = seq[q + (p - seg_start)].upper()
                i += 1
            r += length
            q += length
        elif op in ('I', 'S'):
            q += length
        elif op in ('D', 'N'):
            r += length
    return out


def passes_min_dup_filters(read, region_start, region_end):
    if read.is_secondary or read.is_supplementary:
        return False
    if abs(region_start - read.reference_start) > MIN_DIST * 2:
        return False
    if read.reference_end is None or abs(region_end - read.reference_end) > MIN_DIST * 2:
        return False
    if not read.has_tag('dc') or read.get_tag('dc') < MIN_DUPS:
        return False
    return True


def scan_consensus_bam(bam_path, regions, targets_by_region):
    """Return {position: {consensus read name: base}} for filtered consensus reads."""
    by_pos = defaultdict(dict)
    with pysam.AlignmentFile(str(bam_path), 'rb') as bam:
        for chrom, region_start, region_end in regions:
            targets = targets_by_region.get((chrom, region_start, region_end), [])
            if not targets:
                continue
            for read in bam.fetch(chrom, region_start, region_end):
                if not passes_min_dup_filters(read, region_start, region_end):
                    continue
                if read.cigarstring is None or read.query_sequence is None:
                    continue
                base_map = bases_for_targets(read.reference_start + 1, read.cigarstring, read.query_sequence, targets)
                for pos, base in base_map.items():
                    by_pos[pos][read.query_name] = base
    return by_pos


def scan_raw_bam(bam_path, chrom, region_start, region_end, targets_sorted, qname_filter):
    """Return {position: {raw read name: base}} for the raw reads in qname_filter."""
    cmd = ['samtools', 'view', str(bam_path), f'{chrom}:{region_start}-{region_end}']
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, bufsize=1)
    by_pos = defaultdict(dict)
    for line in proc.stdout:
        if not line or line[0] == '@':
            continue
        f = line.rstrip('\n').split('\t')
        if len(f) < 11:
            continue
        qname, pos1, cigar, seq = f[0], int(f[3]), f[5], f[9]
        if qname not in qname_filter or cigar == '*' or seq == '*':
            continue
        for p, b in bases_for_targets(pos1, cigar, seq, targets_sorted).items():
            by_pos[p][qname] = b
    stderr_text = proc.stderr.read()
    rc = proc.wait()
    if rc != 0:
        raise subprocess.CalledProcessError(rc, cmd, stderr=stderr_text)
    return by_pos


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--data-dir', type=Path, required=True)
    parser.add_argument('--sample', required=True)
    parser.add_argument('--calls', type=Path, required=True)
    parser.add_argument('--regions-bed', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()

    sample = args.sample
    bams = {
        'cons_top': args.data_dir / f'{sample}_pbdup_TOP.consensus_aligned.bam',
        'cons_bottom': args.data_dir / f'{sample}_pbdup_BOTTOM.consensus_aligned.bam',
        'raw_top': args.data_dir / f'{sample}_daPCR.hg38.fa_aligned_TOP.bam',
        'raw_bottom': args.data_dir / f'{sample}_daPCR.hg38.fa_aligned_BOTTOM.bam',
    }
    dup_fastas = {
        'top': args.data_dir / f'{sample}_duplicates_TOP.fa',
        'bottom': args.data_dir / f'{sample}_duplicates_BOTTOM.fa',
    }

    calls = load_calls(args.calls, sample)
    if not calls:
        raise RuntimeError(f'No calls found for {sample} in {args.calls}')

    positions = sorted({int(r['position']) for r in calls})
    region_start, region_end = min(positions), max(positions)
    regions = load_regions(args.regions_bed)
    region_by_pos = region_for_positions(calls, regions)
    targets_by_region = defaultdict(list)
    for pos in positions:
        targets_by_region[region_by_pos[pos]].append(pos)

    group_members = {strand: load_group_members(dup_fastas[strand]) for strand in ('top', 'bottom')}
    cons_by_pos = {
        'top': scan_consensus_bam(bams['cons_top'], regions, targets_by_region),
        'bottom': scan_consensus_bam(bams['cons_bottom'], regions, targets_by_region),
    }

    # ALT-supporting consensus reads for each call, on the strand(s) where the call is valid.
    support = {}
    needed_groups = {'top': set(), 'bottom': set()}
    needed_positions = {'top': set(), 'bottom': set()}
    for idx, row in enumerate(calls):
        pos = int(row['position'])
        alt = row['SECOND_raw'].upper()
        strands = ('top', 'bottom') if row['valid_strands'] == 'both' else (row['valid_strands'],)
        rec = {}
        for strand in strands:
            entries = []
            for qname, base in cons_by_pos[strand].get(pos, {}).items():
                if base != alt:
                    continue
                du = qname[:-10] if qname.endswith('_consensus') else qname
                entries.append((qname, du))
                needed_groups[strand].add(du)
                needed_positions[strand].add(pos)
            rec[strand] = entries
        support[idx] = rec

    # Raw reads belonging to those consensus groups.
    needed_members = {'top': set(), 'bottom': set()}
    for strand in ('top', 'bottom'):
        for du in needed_groups[strand]:
            needed_members[strand].update(group_members[strand].get(du) or {du})

    raw_by_pos = {
        strand: scan_raw_bam(
            bams[f'raw_{strand}'], CHROM, region_start, region_end,
            sorted(needed_positions[strand]), needed_members[strand],
        )
        for strand in ('top', 'bottom')
    }

    out_rows = []
    for idx, row in enumerate(calls):
        pos = int(row['position'])
        ref = row['ref_base'].upper()
        alt = row['SECOND_raw'].upper()
        valid = row['valid_strands']
        strands = ('top', 'bottom') if valid == 'both' else (valid,)

        total_support = 0
        perfect_support = 0
        detail = []
        for strand in strands:
            entries = support[idx].get(strand, [])
            total_support += len(entries)
            qname_to_base = raw_by_pos[strand].get(pos, {})
            cache = {}
            for consensus_qname, du_group in entries:
                if du_group not in cache:
                    members = group_members[strand].get(du_group, {du_group})
                    bases = [qname_to_base.get(m) for m in members]
                    n_alt = sum(1 for b in bases if b == alt)
                    n_ref = sum(1 for b in bases if b == ref)
                    is_perfect = len(bases) > 0 and all(b == alt for b in bases)
                    cache[du_group] = (is_perfect, len(members), n_alt, n_ref)
                is_perfect, n_members, n_alt, n_ref = cache[du_group]
                if is_perfect:
                    perfect_support += 1
                detail.append(
                    f"{strand}:{du_group}:{consensus_qname}:{'perfect' if is_perfect else 'mixed'}:{n_alt}/{n_members}:ref={n_ref}"
                )

        out_rows.append({
            'exon': row['exon'],
            'position': pos,
            'ref_base': ref,
            'alt_base': alt,
            'valid_strands': valid,
            'Sample': sample,
            'total_supporting_consensus': total_support,
            'perfect_supporting_consensus': perfect_support,
            'perfect_proportion': (perfect_support / total_support) if total_support else 0.0,
            'support_details': ';'.join(detail),
        })

    with open(args.output, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(out_rows[0].keys()), delimiter='\t')
        writer.writeheader()
        writer.writerows(out_rows)


if __name__ == '__main__':
    main()
