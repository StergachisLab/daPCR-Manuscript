import os
import sys
import pysam
import csv
import pandas as pd
from glob import glob


min_dist = 30


# Read in target regions from BED
target_BED = 'PIK3CA_regions.bed'
regions = dict()
with open(target_BED) as fr:
    reader = csv.reader(fr, delimiter="\t")
    for line in reader:
        k = line[0].strip()
        if k not in regions.keys():
            regions[k] = {'starts':[], 'ends':[]}
        regions[k]['starts'].append(int(line[1]))
        regions[k]['ends'].append(int(line[2]))
region_lists = []
for chrom,coords in regions.items():
    for i in range(len(coords['starts'])):
        region_lists.append([chrom, int(coords['starts'][i]), int(coords['ends'][i])])


# Quantify basecalls of raw reads -------------------------------------------------------------------
raw_bams_top = sorted(glob('data/*/Ex*.fa_aligned_TOP.bam'))
raw_bams_bottom = sorted(glob('data/*/Ex*.fa_aligned_BOTTOM.bam'))

for i in range(len(raw_bams_top)):
    sample_name = '_'.join(os.path.basename(raw_bams_top[i]).split('_')[:4])
    aln_top = raw_bams_top[i]
    aln_bot = raw_bams_bottom[i]
    # Track allele counts in 1-based coordinates that match IGV. (BED and BAM are 0-based)
    # "valid_strands" indicates whether both or only top or bottom can be used for quantification at C->T (or G->A) sites.
    top_lookup = {'A':'top_A', 'C':'top_C', 'G':'top_G', 'T':'top_T'}
    bottom_lookup = {'A':'bottom_A', 'C':'bottom_C', 'G':'bottom_G', 'T':'bottom_T'}
    base_counts = dict()
    for rl in region_lists:
        chrom = rl[0]
        # Don't add positions within "min_dist" from the read ends
        for pos in range(rl[1]+1+min_dist, rl[2]+1-min_dist):
            base_counts[f'{chrom}:{pos}'] = {'chrom':chrom, 'position':pos, 'ref_base':None, 'valid_strands':None, 'top_A':0, 'top_C':0, 'top_G':0, 'top_T':0, 'bottom_A':0, 'bottom_C':0, 'bottom_G':0, 'bottom_T':0, 'total_A':0, 'total_C':0, 'total_G':0, 'total_T':0}
    for rl in region_lists:
        chrom = rl[0]
        rStart = rl[1]
        rEnd = rl[2]
        # Top Strand Consensus Reads
        py_aln_top = pysam.AlignmentFile(aln_top, "rb")
        for read in py_aln_top.fetch(chrom, rStart, rEnd):
            if read.is_secondary == False and read.is_supplementary == False:
                if abs(rStart - read.reference_start) <= min_dist*2 and abs(rEnd - read.reference_end) <= min_dist*2:
                    seq = read.seq
                    pair = read.get_aligned_pairs(matches_only=False, with_seq=True)
                    for pos in pair:
                        if pos[0] != None and pos[1] != None: # ignore insertions & deletions
                            mcoord = pos[0]
                            ref_coord = pos[1] + 1
                            ref_base = pos[2].upper()
                            read_base = seq[mcoord]
                            pos_key = f'{chrom}:{ref_coord}'
                            if pos_key in base_counts.keys():
                                base_counts[pos_key]['ref_base'] = ref_base
                                if ref_base == 'C':
                                    base_counts[pos_key]['valid_strands'] = 'bottom'
                                elif ref_base == 'G':
                                    base_counts[pos_key]['valid_strands'] = 'top'
                                else:
                                    base_counts[pos_key]['valid_strands'] = 'both'
                                base_counts[pos_key][top_lookup[read_base]] += 1
        py_aln_top.close()
        # Bottom Strand Consensus Reads
        py_aln_bottom = pysam.AlignmentFile(aln_bot, "rb")
        for read in py_aln_bottom.fetch(chrom, rStart, rEnd):
            if read.is_secondary == False and read.is_supplementary == False:
                if abs(rStart - read.reference_start) <= min_dist*2 and abs(rEnd - read.reference_end) <= min_dist*2:
                    seq = read.seq
                    pair = read.get_aligned_pairs(matches_only=False, with_seq=True)
                    for pos in pair:
                        if pos[0] != None and pos[1] != None: # ignore insertions & deletions
                            mcoord = pos[0]
                            ref_coord = pos[1] + 1
                            ref_base = pos[2].upper()
                            read_base = seq[mcoord]
                            pos_key = f'{chrom}:{ref_coord}'
                            if pos_key in base_counts.keys():
                                base_counts[pos_key]['ref_base'] = ref_base
                                if ref_base == 'G':
                                    base_counts[pos_key]['valid_strands'] = 'top'
                                elif ref_base == 'C':
                                    base_counts[pos_key]['valid_strands'] = 'bottom'
                                else:
                                    base_counts[pos_key]['valid_strands'] = 'both'
                                base_counts[pos_key][bottom_lookup[read_base]] += 1
        py_aln_bottom.close()
    df = pd.DataFrame.from_dict(base_counts, orient="index")
    df.to_csv(f'{os.path.dirname(raw_bams_top[i])}/{sample_name}_AllReads_daPCR_baseCounts.tsv', sep='\t', index=False)


# Quantify MinDup Consensus Reads --------------------------------------------------------------------

min_dups = 3
top_bams = sorted(glob('data/*/*_pbdup_TOP.consensus_aligned.bam'))
bot_bams = sorted(glob('data/*/*_pbdup_BOTTOM.consensus_aligned.bam'))

for i in range(len(top_bams)):
    cons_aln_top = top_bams[i]
    cons_aln_bot = bot_bams[i]
    # Track allele counts in 1-based coordinates that match IGV. (BED and BAM are 0-based) !!!
    # "valid_strands" indicates whether both or only top or bottom can be used for quantification at C->T (or G->A) sites.
    top_lookup = {'A':'top_A', 'C':'top_C', 'G':'top_G', 'T':'top_T'}
    bottom_lookup = {'A':'bottom_A', 'C':'bottom_C', 'G':'bottom_G', 'T':'bottom_T'}
    base_counts = dict()
    for rl in region_lists:
        chrom = rl[0]
        # Don't add positions within "min_dist" from the read ends
        for pos in range(rl[1]+1+min_dist, rl[2]+1-min_dist):
            base_counts[f'{chrom}:{pos}'] = {'chrom':chrom, 'position':pos, 'ref_base':None, 'valid_strands':None, 'top_A':0, 'top_C':0, 'top_G':0, 'top_T':0, 'bottom_A':0, 'bottom_C':0, 'bottom_G':0, 'bottom_T':0}
    for rl in region_lists:
        chrom = rl[0]
        rStart = rl[1]
        rEnd = rl[2]
        # Top Strand Consensus Reads
        py_cons_aln_top = pysam.AlignmentFile(cons_aln_top, "rb")
        for read in py_cons_aln_top.fetch(chrom, rStart, rEnd):
            if read.is_secondary == False and read.is_supplementary == False:
                if abs(rStart - read.reference_start) <= min_dist*2 and abs(rEnd - read.reference_end) <= min_dist*2:
                    dup_count = read.get_tag('dc')
                    if dup_count >= min_dups:
                        seq = read.seq
                        pair = read.get_aligned_pairs(matches_only=False, with_seq=True)
                        for pos in pair:
                            if pos[0] != None and pos[1] != None: # ignore insertions & deletions
                                mcoord = pos[0]
                                ref_coord = pos[1] + 1
                                ref_base = pos[2].upper()
                                read_base = seq[mcoord]
                                pos_key = f'{chrom}:{ref_coord}'
                                if pos_key in base_counts.keys():
                                    base_counts[pos_key]['ref_base'] = ref_base
                                    if ref_base == 'C':
                                        base_counts[pos_key]['valid_strands'] = 'bottom'
                                    elif ref_base == 'G':
                                        base_counts[pos_key]['valid_strands'] = 'top'
                                    else:
                                        base_counts[pos_key]['valid_strands'] = 'both'
                                    base_counts[pos_key][top_lookup[read_base]] += 1
        py_cons_aln_top.close()
        # Bottom Strand Consensus Reads
        py_cons_aln_bottom = pysam.AlignmentFile(cons_aln_bot, "rb")
        for read in py_cons_aln_bottom.fetch(chrom, rStart, rEnd):
            if read.is_secondary == False and read.is_supplementary == False:
                if abs(rStart - read.reference_start) <= min_dist*2 and abs(rEnd - read.reference_end) <= min_dist*2:
                    dup_count = read.get_tag('dc')
                    if dup_count >= min_dups:
                        seq = read.seq
                        pair = read.get_aligned_pairs(matches_only=False, with_seq=True)
                        for pos in pair:
                            if pos[0] != None and pos[1] != None: # ignore insertions & deletions
                                mcoord = pos[0]
                                ref_coord = pos[1] + 1
                                ref_base = pos[2].upper()
                                read_base = seq[mcoord]
                                pos_key = f'{chrom}:{ref_coord}'
                                if pos_key in base_counts.keys():
                                    base_counts[pos_key]['ref_base'] = ref_base
                                    if ref_base == 'G':
                                        base_counts[pos_key]['valid_strands'] = 'top'
                                    elif ref_base == 'C':
                                        base_counts[pos_key]['valid_strands'] = 'bottom'
                                    else:
                                        base_counts[pos_key]['valid_strands'] = 'both'
                                    base_counts[pos_key][bottom_lookup[read_base]] += 1
        py_cons_aln_bottom.close()
    df = pd.DataFrame.from_dict(base_counts, orient="index")
    file_temp = f'_daPCR_baseCounts_minDup-{min_dups}.tsv'
    out_df_name = cons_aln_top.replace('_pbdup_TOP.consensus_aligned.bam', file_temp)
    df.to_csv(out_df_name, sep='\t', index=False)

