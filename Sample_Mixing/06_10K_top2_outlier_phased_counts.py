import pandas as pd
import os
from glob import glob
import pysam
import csv


""" Generate phased counts for the 1:10,000 libraries for the pre-determined Top2 basecalls from the consensus reads with a minimum of 3 duplciate primary reads. """

min_dist = 30
min_dups = 3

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


phasing_calls = pd.read_csv('phasing_calls_consensus_Min3Dup_10K.csv')
phased_zmws = set(phasing_calls['ZMW'])

haps = ['GM12878_Paternal','GM12878_Maternal','HG002_Paternal','HG002_Maternal','Unphased']

top_bams = sorted(glob('data/*/*10K*_pbdup_TOP.consensus_aligned.bam'))
bot_bams = sorted(glob('data/*/*10K*_pbdup_BOTTOM.consensus_aligned.bam'))

for i in range(len(top_bams)):
    cons_aln_top = top_bams[i]
    cons_aln_bot = bot_bams[i]
    # Track allele counts in 1-based coordinates that match IGV. (BED and BAM are 0-based)
    # "valid_strands" indicates whether both or only top or bottom can be used for quantification at C->T (or G->A) sites.
    top_lookup = {'A':'top_A', 'C':'top_C', 'G':'top_G', 'T':'top_T'}
    bottom_lookup = {'A':'bottom_A', 'C':'bottom_C', 'G':'bottom_G', 'T':'bottom_T'}
    base_counts_haps = {h:dict() for h in haps}
    for rl in region_lists:
        chrom = rl[0]
        # Don't add positions within "min_dist" from the read ends
        for d in base_counts_haps.values():
            for pos in range(rl[1]+1+min_dist, rl[2]+1-min_dist):
                d[pos] = {'position':pos, 'top_A':0, 'top_C':0, 'top_G':0, 'top_T':0, 'bottom_A':0, 'bottom_C':0, 'bottom_G':0, 'bottom_T':0}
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
                    if dup_count >= min_dups and read.qname in phased_zmws:
                        phase = phasing_calls.loc[phasing_calls['ZMW'] == read.qname].Haplotype.item()
                        seq = read.seq
                        pair = read.get_aligned_pairs(matches_only=False, with_seq=True)
                        for pos in pair:
                            if pos[0] != None and pos[1] != None: # ignore insertions & deletions
                                mcoord = pos[0]
                                ref_coord = pos[1] + 1
                                read_base = seq[mcoord]
                                if ref_coord in base_counts_haps[phase].keys():
                                    base_counts_haps[phase][ref_coord][top_lookup[read_base]] += 1
        py_cons_aln_top.close()
        # Bottom Strand Consensus Reads
        py_cons_aln_bottom = pysam.AlignmentFile(cons_aln_bot, "rb")
        for read in py_cons_aln_bottom.fetch(chrom, rStart, rEnd):
            if read.is_secondary == False and read.is_supplementary == False:
                if abs(rStart - read.reference_start) <= min_dist*2 and abs(rEnd - read.reference_end) <= min_dist*2:
                    dup_count = read.get_tag('dc')
                    if dup_count >= min_dups and read.qname in phased_zmws:
                        phase = phasing_calls.loc[phasing_calls['ZMW'] == read.qname].Haplotype.item()
                        seq = read.seq
                        pair = read.get_aligned_pairs(matches_only=False, with_seq=True)
                        for pos in pair:
                            if pos[0] != None and pos[1] != None: # ignore insertions & deletions
                                mcoord = pos[0]
                                ref_coord = pos[1] + 1
                                read_base = seq[mcoord]
                                if ref_coord in base_counts_haps[phase].keys():
                                    base_counts_haps[phase][ref_coord][bottom_lookup[read_base]] += 1
        py_cons_aln_bottom.close()
        # Merge counts from each Haplotype assignment
        dfs = []
        for hap,d in base_counts_haps.items():
            df = pd.DataFrame.from_dict(d, orient="index")
            df['Haplotype'] = hap
            dfs.append(df)
        dfs_merged = pd.concat(dfs)
        file_temp = f'_daPCR_baseCounts_minDup-{min_dups}_PHASED.tsv'
        out_df_name = cons_aln_top.replace('_pbdup_TOP.consensus_aligned.bam', file_temp)
        dfs_merged.to_csv(out_df_name, sep='\t', index=False)


top2_vars = pd.read_csv('titration_all_positions_top2_variants_minDup-3.tsv', delimiter="\t", low_memory=False)
top2_vars_10k = top2_vars[top2_vars['MIX'] == '10K'][['position','FIRST', 'SECOND', 'obs1', 'obs2','Homopolymer_FIRST','Homopolymer_SECOND']]
top2_vars_10k.index = top2_vars_10k['position']

for hap in haps:
    top2_vars_10k[f'{hap}_FIRST'] = None
    top2_vars_10k[f'{hap}_SECOND'] = None
top2_vars_10k['base_combo'] = top2_vars_10k.apply(lambda row: ''.join(sorted([row['FIRST'], row['SECOND']])), axis=1)


# Exon 9 vs 20 coordinates
reg_pos = {'Ex9':set([i for i in range(179214924+1,179218918+1)]), 'Ex20':set([i for i in range(179229955+1,179234791+1)])}

# MinDup Consensus Reads Top2 -------------------------------------------
processed_dfs_MinDups = []
counts_files = glob(f'data/*/Ex*_10K*_bc????_daPCR_baseCounts_minDup-{min_dups}_PHASED.tsv')

for c_file in counts_files:
    region = os.path.basename(c_file).split('_')[0]
    mix = os.path.basename(c_file).split('_')[1]
    base_counts_df_raw = pd.read_csv(c_file, sep='\t')
    base_counts_df_raw['REGION'] = region
    base_counts_df_raw['MIX'] = mix
    base_counts_df = base_counts_df_raw[(base_counts_df_raw['position'].isin(reg_pos[region])) & (base_counts_df_raw['MIX'] == mix)].copy()
    base_counts_df.index = base_counts_df['position']
    # for each position, sum counts of Top2 variants for each haplotype
    # counting actual base calls from applicable strands (Not counting C+T for top strand C for example)
    # Treat C/T and G/A separately to only count reads from bottom and top strands, respectively
    for hap in haps:
        # A
        filt_pos = top2_vars_10k.loc[(top2_vars_10k['FIRST'] == 'A') & (~top2_vars_10k['base_combo'].isin(['CT','GA'])), 'position']
        counts = base_counts_df[(base_counts_df['Haplotype'] == hap) & (base_counts_df['position'].isin(filt_pos))]['top_A'] + base_counts_df[(base_counts_df['Haplotype'] == hap) & (base_counts_df['position'].isin(filt_pos))]['bottom_A']
        top2_vars_10k[f'{hap}_FIRST'] = top2_vars_10k.index.map(lambda i: counts[i] if i in counts else top2_vars_10k.at[i, f'{hap}_FIRST'])
        # C
        filt_pos = top2_vars_10k.loc[(top2_vars_10k['FIRST'] == 'C') & (~top2_vars_10k['base_combo'].isin(['CT','GA'])), 'position']
        counts = base_counts_df[(base_counts_df['Haplotype'] == hap) & (base_counts_df['position'].isin(filt_pos))]['bottom_C']
        top2_vars_10k[f'{hap}_FIRST'] = top2_vars_10k.index.map(lambda i: counts[i] if i in counts else top2_vars_10k.at[i, f'{hap}_FIRST'])
        # G
        filt_pos = top2_vars_10k.loc[(top2_vars_10k['FIRST'] == 'G') & (~top2_vars_10k['base_combo'].isin(['CT','GA'])), 'position']
        counts = base_counts_df[(base_counts_df['Haplotype'] == hap) & (base_counts_df['position'].isin(filt_pos))]['top_G']
        top2_vars_10k[f'{hap}_FIRST'] = top2_vars_10k.index.map(lambda i: counts[i] if i in counts else top2_vars_10k.at[i, f'{hap}_FIRST'])
        # T
        filt_pos = top2_vars_10k.loc[(top2_vars_10k['FIRST'] == 'T') & (~top2_vars_10k['base_combo'].isin(['CT','GA'])), 'position']
        counts = base_counts_df[(base_counts_df['Haplotype'] == hap) & (base_counts_df['position'].isin(filt_pos))]['top_T'] + base_counts_df[(base_counts_df['Haplotype'] == hap) & (base_counts_df['position'].isin(filt_pos))]['bottom_T']
        top2_vars_10k[f'{hap}_FIRST'] = top2_vars_10k.index.map(lambda i: counts[i] if i in counts else top2_vars_10k.at[i, f'{hap}_FIRST'])
        # CT combos (Only count from bottom strand for both C & T) -----------------------------
        # C
        filt_pos = top2_vars_10k.loc[(top2_vars_10k['FIRST'] == 'C') & (top2_vars_10k['base_combo'] == 'CT'), 'position']
        counts = base_counts_df[(base_counts_df['Haplotype'] == hap) & (base_counts_df['position'].isin(filt_pos))]['bottom_C']
        top2_vars_10k[f'{hap}_FIRST'] = top2_vars_10k.index.map(lambda i: counts[i] if i in counts else top2_vars_10k.at[i, f'{hap}_FIRST'])
        # T
        filt_pos = top2_vars_10k.loc[(top2_vars_10k['FIRST'] == 'T') & (top2_vars_10k['base_combo'] == 'CT'), 'position']
        counts = base_counts_df[(base_counts_df['Haplotype'] == hap) & (base_counts_df['position'].isin(filt_pos))]['bottom_T']
        top2_vars_10k[f'{hap}_FIRST'] = top2_vars_10k.index.map(lambda i: counts[i] if i in counts else top2_vars_10k.at[i, f'{hap}_FIRST'])
        # GA combos (Only count from top strand for both G & A) -----------------------------
        # G
        filt_pos = top2_vars_10k.loc[(top2_vars_10k['FIRST'] == 'G') & (top2_vars_10k['base_combo'] == 'AG'), 'position']
        counts = base_counts_df[(base_counts_df['Haplotype'] == hap) & (base_counts_df['position'].isin(filt_pos))]['top_G']
        top2_vars_10k[f'{hap}_FIRST'] = top2_vars_10k.index.map(lambda i: counts[i] if i in counts else top2_vars_10k.at[i, f'{hap}_FIRST'])
        # A
        filt_pos = top2_vars_10k.loc[(top2_vars_10k['FIRST'] == 'A') & (top2_vars_10k['base_combo'] == 'AG'), 'position']
        counts = base_counts_df[(base_counts_df['Haplotype'] == hap) & (base_counts_df['position'].isin(filt_pos))]['top_A']
        top2_vars_10k[f'{hap}_FIRST'] = top2_vars_10k.index.map(lambda i: counts[i] if i in counts else top2_vars_10k.at[i, f'{hap}_FIRST'])
    for hap in haps:
        # A
        filt_pos = top2_vars_10k.loc[(top2_vars_10k['SECOND'] == 'A') & (~top2_vars_10k['base_combo'].isin(['CT','GA'])), 'position']
        counts = base_counts_df[(base_counts_df['Haplotype'] == hap) & (base_counts_df['position'].isin(filt_pos))]['top_A'] + base_counts_df[(base_counts_df['Haplotype'] == hap) & (base_counts_df['position'].isin(filt_pos))]['bottom_A']
        top2_vars_10k[f'{hap}_SECOND'] = top2_vars_10k.index.map(lambda i: counts[i] if i in counts else top2_vars_10k.at[i, f'{hap}_SECOND'])
        # C
        filt_pos = top2_vars_10k.loc[(top2_vars_10k['SECOND'] == 'C') & (~top2_vars_10k['base_combo'].isin(['CT','GA'])), 'position']
        counts = base_counts_df[(base_counts_df['Haplotype'] == hap) & (base_counts_df['position'].isin(filt_pos))]['bottom_C']
        top2_vars_10k[f'{hap}_SECOND'] = top2_vars_10k.index.map(lambda i: counts[i] if i in counts else top2_vars_10k.at[i, f'{hap}_SECOND'])
        # G
        filt_pos = top2_vars_10k.loc[(top2_vars_10k['SECOND'] == 'G') & (~top2_vars_10k['base_combo'].isin(['CT','GA'])), 'position']
        counts = base_counts_df[(base_counts_df['Haplotype'] == hap) & (base_counts_df['position'].isin(filt_pos))]['top_G']
        top2_vars_10k[f'{hap}_SECOND'] = top2_vars_10k.index.map(lambda i: counts[i] if i in counts else top2_vars_10k.at[i, f'{hap}_SECOND'])
        # T
        filt_pos = top2_vars_10k.loc[(top2_vars_10k['SECOND'] == 'T') & (~top2_vars_10k['base_combo'].isin(['CT','GA'])), 'position']
        counts = base_counts_df[(base_counts_df['Haplotype'] == hap) & (base_counts_df['position'].isin(filt_pos))]['top_T'] + base_counts_df[(base_counts_df['Haplotype'] == hap) & (base_counts_df['position'].isin(filt_pos))]['bottom_T']
        top2_vars_10k[f'{hap}_SECOND'] = top2_vars_10k.index.map(lambda i: counts[i] if i in counts else top2_vars_10k.at[i, f'{hap}_SECOND'])
        # CT combos (Only count from bottom strand for both C & T) -----------------------------
        # C
        filt_pos = top2_vars_10k.loc[(top2_vars_10k['SECOND'] == 'C') & (top2_vars_10k['base_combo'] == 'CT'), 'position']
        counts = base_counts_df[(base_counts_df['Haplotype'] == hap) & (base_counts_df['position'].isin(filt_pos))]['bottom_C']
        top2_vars_10k[f'{hap}_SECOND'] = top2_vars_10k.index.map(lambda i: counts[i] if i in counts else top2_vars_10k.at[i, f'{hap}_SECOND'])
        # T
        filt_pos = top2_vars_10k.loc[(top2_vars_10k['SECOND'] == 'T') & (top2_vars_10k['base_combo'] == 'CT'), 'position']
        counts = base_counts_df[(base_counts_df['Haplotype'] == hap) & (base_counts_df['position'].isin(filt_pos))]['bottom_T']
        top2_vars_10k[f'{hap}_SECOND'] = top2_vars_10k.index.map(lambda i: counts[i] if i in counts else top2_vars_10k.at[i, f'{hap}_SECOND'])
        # GA combos (Only count from top strand for both G & A) -----------------------------
        # G
        filt_pos = top2_vars_10k.loc[(top2_vars_10k['SECOND'] == 'G') & (top2_vars_10k['base_combo'] == 'AG'), 'position']
        counts = base_counts_df[(base_counts_df['Haplotype'] == hap) & (base_counts_df['position'].isin(filt_pos))]['top_G']
        top2_vars_10k[f'{hap}_SECOND'] = top2_vars_10k.index.map(lambda i: counts[i] if i in counts else top2_vars_10k.at[i, f'{hap}_SECOND'])
        # A
        filt_pos = top2_vars_10k.loc[(top2_vars_10k['SECOND'] == 'A') & (top2_vars_10k['base_combo'] == 'AG'), 'position']
        counts = base_counts_df[(base_counts_df['Haplotype'] == hap) & (base_counts_df['position'].isin(filt_pos))]['top_A']
        top2_vars_10k[f'{hap}_SECOND'] = top2_vars_10k.index.map(lambda i: counts[i] if i in counts else top2_vars_10k.at[i, f'{hap}_SECOND'])

# Write phased counts
top2_vars_10k.to_csv('titration_all_positions_top2_variants_minDup-3_PHASED.tsv', sep="\t", index=False)


# Confirm GM12878_Maternal reads for ch3:179233006 A ----------------------------------
var_zmws = []
phasing_calls = pd.read_csv('phasing_calls_consensus_Min3Dup_10K.csv')
phased_GM_Mat_zmws = set(phasing_calls[phasing_calls['Haplotype'] == 'GM12878_Maternal']['ZMW'])

cons_aln_top = 'data/Ex20_10K_PS01144_bc2010/Ex20_10K_PS01144_bc2010_pbdup_TOP.consensus_aligned.bam'
cons_aln_bottom = 'data/Ex20_10K_PS01144_bc2010/Ex20_10K_PS01144_bc2010_pbdup_BOTTOM.consensus_aligned.bam'

py_aln = pysam.AlignmentFile(cons_aln_top, "rb")
for read in py_aln.fetch():
    if read.qname in phased_GM_Mat_zmws:
        seq = read.seq
        pair = read.get_aligned_pairs(matches_only=False, with_seq=True)
        for pos in pair:
            if pos[0] != None and pos[1] != None: # ignore insertions & deletions
                mcoord = pos[0]
                ref_coord = pos[1] + 1
                read_base = seq[mcoord]
                if ref_coord == 179233006 and read_base == 'A':
                    var_zmws.append(read.qname)
py_aln.close()

py_aln = pysam.AlignmentFile(cons_aln_bottom, "rb")
for read in py_aln.fetch():
    if read.qname in phased_GM_Mat_zmws:
        seq = read.seq
        pair = read.get_aligned_pairs(matches_only=False, with_seq=True)
        for pos in pair:
            if pos[0] != None and pos[1] != None: # ignore insertions & deletions
                mcoord = pos[0]
                ref_coord = pos[1] + 1
                read_base = seq[mcoord]
                if ref_coord == 179233006 and read_base == 'A':
                    var_zmws.append(read.qname)
py_aln.close()

with open('somatic_var_179233006_10K_zmws.txt','w') as fout:
    for z in var_zmws:
        fout.write(f'{z}\n')
