import pysam
import csv
import pandas as pd
from glob import glob
import re


min_dist = 30
min_dups = 3


# Exon 9 vs 20 coordinates
reg_pos = {'Ex9':set([i for i in range(179214924+1,179218918+1)]), 'Ex20':set([i for i in range(179229955+1,179234791+1)])}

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


# Quantify MinDup Consensus Reads --------------------------------------------------------------------
top_bams = sorted(glob('data/*/PS*_pbdup_TOP.consensus_aligned.bam'))
bot_bams = sorted(glob('data/*/PS*_pbdup_BOTTOM.consensus_aligned.bam'))

for i in range(len(top_bams)):
    cons_aln_top = top_bams[i]
    cons_aln_bot = bot_bams[i]
    # Track allele counts in 1-based coordinates that match IGV. (BED and BAM are 0-based)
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



# MinDup Consensus Reads Top2 -------------------------------------------

# Output both merged (C+T) counts and raw counts (only one strand)
def handle_counts_da(d, REF, ALT): # REF and ALT are the expected vars based on the VCFs
    var_key = ''.join(sorted([REF,ALT]))
    strands = 'both'
    if REF == ALT:
        top_counts = {REF:0}
        bot_counts = {REF:0}
    else:
        top_counts = {REF:0, ALT:0}
        bot_counts = {REF:0, ALT:0}
    if var_key == 'CT': # take only bottom strand
        bot_counts['C'] = d['bottom_C']
        bot_counts['T'] = d['bottom_T']
        strands = 'bottom'
    elif var_key == 'AG': # take only top strand
        top_counts['A'] = d['top_A']
        top_counts['G'] = d['top_G']
        strands = 'top'
    elif var_key == 'AC': # C is C+T
        top_counts['A'] = d['top_A']
        top_counts['C'] = d['top_C'] + d['top_T']
        bot_counts['A'] = d['bottom_A']
        bot_counts['C'] = d['bottom_C']
    elif var_key == 'CC': # C is C+T
        top_counts['C'] = d['top_C'] + d['top_T']
        bot_counts['C'] = d['bottom_C']
    elif var_key == 'CG': # top C is C+T, bot G is G+A
        top_counts['C'] = d['top_C'] + d['top_T']
        top_counts['G'] = d['top_G']
        bot_counts['C'] = d['bottom_C']
        bot_counts['G'] = d['bottom_G'] + d['bottom_A']
    elif var_key == 'GG': # G is G+A
        top_counts['G'] = d['top_G']
        bot_counts['G'] = d['bottom_G'] + d['bottom_A']
    elif var_key == 'GT': # G is G+A
        top_counts['G'] = d['top_G']
        top_counts['T'] = d['top_T']
        bot_counts['G'] = d['bottom_G'] + d['bottom_A']
        bot_counts['T'] = d['bottom_T']
    else: # no C or G, take counts from both strands
        # (will update twice for homozygous, can fix later)
        top_counts[REF] = d[f'top_{REF}']
        top_counts[ALT] = d[f'top_{ALT}']
        bot_counts[REF] = d[f'bottom_{REF}']
        bot_counts[ALT] = d[f'bottom_{ALT}']
    return(top_counts, bot_counts, strands)

def raw_counts_da(d, REF, ALT): # REF and ALT are the expected vars based on the VCFs
    var_key = ''.join(sorted([REF,ALT]))
    strands = 'both'
    if REF == ALT:
        top_counts = {REF:0}
        bot_counts = {REF:0}
    else:
        top_counts = {REF:0, ALT:0}
        bot_counts = {REF:0, ALT:0}
    if var_key == 'CG':
        strands = 'neither'
    elif 'C' in var_key: # take only bottom strand
        bot_counts[REF] = d[f'bottom_{REF}']
        bot_counts[ALT] = d[f'bottom_{ALT}']
        strands = 'bottom'
    elif 'G' in var_key: # take only top strand
        top_counts[REF] = d[f'top_{REF}']
        top_counts[ALT] = d[f'top_{ALT}']
        strands = 'top'
    else: # no C or G, take counts from both strands
        top_counts[REF] = d[f'top_{REF}']
        top_counts[ALT] = d[f'top_{ALT}']
        bot_counts[REF] = d[f'bottom_{REF}']
        bot_counts[ALT] = d[f'bottom_{ALT}']
    return(top_counts, bot_counts, strands)


processed_dfs_MinDups = []
counts_files = sorted(glob(f'data/*/PS*_daPCR_baseCounts_minDup-{min_dups}.tsv'))

for c_file in counts_files:
    sname = c_file.split('/')[1]
    base_counts_df = pd.read_csv(c_file, sep='\t')
    base_counts_df.insert(0, 'Sample', sname)
    base_counts = base_counts_df.to_dict(orient='records')
    # total base counts by strand for strand normalization
    base_counts_df['top_counts'] = base_counts_df[['top_A','top_C','top_G','top_T']].sum(axis=1)
    base_counts_df['bottom_counts'] = base_counts_df[['bottom_A','bottom_C','bottom_G','bottom_T']].sum(axis=1)
    base_counts_df['scaled_A'] = 0.0
    base_counts_df['scaled_C'] = 0.0
    base_counts_df['scaled_G'] = 0.0
    base_counts_df['scaled_T'] = 0.0
    # both strands
    base_counts_df.loc[base_counts_df['valid_strands'] == 'both', 'total_A'] = base_counts_df[base_counts_df['valid_strands'] == 'both']['top_A'] + base_counts_df[base_counts_df['valid_strands'] == 'both']['bottom_A']
    base_counts_df.loc[base_counts_df['valid_strands'] == 'both', 'total_C'] = base_counts_df[base_counts_df['valid_strands'] == 'both']['top_C'] + base_counts_df[base_counts_df['valid_strands'] == 'both']['bottom_C']
    base_counts_df.loc[base_counts_df['valid_strands'] == 'both', 'total_G'] = base_counts_df[base_counts_df['valid_strands'] == 'both']['top_G'] + base_counts_df[base_counts_df['valid_strands'] == 'both']['bottom_G']
    base_counts_df.loc[base_counts_df['valid_strands'] == 'both', 'total_T'] = base_counts_df[base_counts_df['valid_strands'] == 'both']['top_T'] + base_counts_df[base_counts_df['valid_strands'] == 'both']['bottom_T']
    # (don't scale counts if both strands are represented)
    base_counts_df.loc[base_counts_df['valid_strands'] == 'both', 'scaled_A'] = base_counts_df[base_counts_df['valid_strands'] == 'both']['total_A'] / base_counts_df[base_counts_df['valid_strands'] == 'both'][['top_counts','bottom_counts']].sum(axis=1)
    base_counts_df.loc[base_counts_df['valid_strands'] == 'both', 'scaled_C'] = base_counts_df[base_counts_df['valid_strands'] == 'both']['total_C'] / base_counts_df[base_counts_df['valid_strands'] == 'both'][['top_counts','bottom_counts']].sum(axis=1)
    base_counts_df.loc[base_counts_df['valid_strands'] == 'both', 'scaled_G'] = base_counts_df[base_counts_df['valid_strands'] == 'both']['total_G'] / base_counts_df[base_counts_df['valid_strands'] == 'both'][['top_counts','bottom_counts']].sum(axis=1)
    base_counts_df.loc[base_counts_df['valid_strands'] == 'both', 'scaled_T'] = base_counts_df[base_counts_df['valid_strands'] == 'both']['total_T'] / base_counts_df[base_counts_df['valid_strands'] == 'both'][['top_counts','bottom_counts']].sum(axis=1)
    # top only (G base)
    base_counts_df.loc[base_counts_df['valid_strands'] == 'top', 'total_A'] = base_counts_df[base_counts_df['valid_strands'] == 'top']['top_A']
    base_counts_df.loc[base_counts_df['valid_strands'] == 'top', 'total_G'] = base_counts_df[base_counts_df['valid_strands'] == 'top']['top_G']
    base_counts_df.loc[base_counts_df['valid_strands'] == 'top', 'total_C'] = base_counts_df[base_counts_df['valid_strands'] == 'top']['bottom_C']
    base_counts_df.loc[base_counts_df['valid_strands'] == 'top', 'total_T'] = base_counts_df[base_counts_df['valid_strands'] == 'top']['bottom_T']
    base_counts_df.loc[base_counts_df['valid_strands'] == 'top', 'scaled_A'] = base_counts_df[base_counts_df['valid_strands'] == 'top']['top_A'] / base_counts_df[base_counts_df['valid_strands'] == 'top']['top_counts']
    base_counts_df.loc[base_counts_df['valid_strands'] == 'top', 'scaled_G'] = base_counts_df[base_counts_df['valid_strands'] == 'top']['top_G'] / base_counts_df[base_counts_df['valid_strands'] == 'top']['top_counts']
    base_counts_df.loc[base_counts_df['valid_strands'] == 'top', 'scaled_C'] = base_counts_df[base_counts_df['valid_strands'] == 'top']['bottom_C'] / base_counts_df[base_counts_df['valid_strands'] == 'top']['bottom_counts']
    base_counts_df.loc[base_counts_df['valid_strands'] == 'top', 'scaled_T'] = base_counts_df[base_counts_df['valid_strands'] == 'top']['bottom_T'] / base_counts_df[base_counts_df['valid_strands'] == 'top']['bottom_counts']
    # bottom only (C base)
    base_counts_df.loc[base_counts_df['valid_strands'] == 'bottom', 'total_C'] = base_counts_df[base_counts_df['valid_strands'] == 'bottom']['bottom_C']
    base_counts_df.loc[base_counts_df['valid_strands'] == 'bottom', 'total_T'] = base_counts_df[base_counts_df['valid_strands'] == 'bottom']['bottom_T']
    base_counts_df.loc[base_counts_df['valid_strands'] == 'bottom', 'total_A'] = base_counts_df[base_counts_df['valid_strands'] == 'bottom']['top_A']
    base_counts_df.loc[base_counts_df['valid_strands'] == 'bottom', 'total_G'] = base_counts_df[base_counts_df['valid_strands'] == 'bottom']['top_G']
    base_counts_df.loc[base_counts_df['valid_strands'] == 'bottom', 'scaled_C'] = base_counts_df[base_counts_df['valid_strands'] == 'bottom']['bottom_C'] / base_counts_df[base_counts_df['valid_strands'] == 'bottom']['bottom_counts']
    base_counts_df.loc[base_counts_df['valid_strands'] == 'bottom', 'scaled_T'] = base_counts_df[base_counts_df['valid_strands'] == 'bottom']['bottom_T'] / base_counts_df[base_counts_df['valid_strands'] == 'bottom']['bottom_counts']
    base_counts_df.loc[base_counts_df['valid_strands'] == 'bottom', 'scaled_A'] = base_counts_df[base_counts_df['valid_strands'] == 'bottom']['top_A'] / base_counts_df[base_counts_df['valid_strands'] == 'bottom']['top_counts']
    base_counts_df.loc[base_counts_df['valid_strands'] == 'bottom', 'scaled_G'] = base_counts_df[base_counts_df['valid_strands'] == 'bottom']['top_G'] / base_counts_df[base_counts_df['valid_strands'] == 'bottom']['top_counts']
    # Find second most common base
    top_two = base_counts_df[['scaled_A','scaled_C','scaled_G','scaled_T']].apply(lambda row: row.nlargest(2).index.tolist(), axis=1)
    # if 2nd base in C/G, adjust strands accordingly
    top_two_bases = [[row[0].lstrip('scaled_'),row[1].lstrip('scaled_')] for row in top_two]
    base_counts_df['FIRST_merged'] = None
    base_counts_df['SECOND_merged'] = None
    base_counts_df['obs1_merged'] = None
    base_counts_df['obs2_merged'] = None
    base_counts_df['FIRST_raw'] = None
    base_counts_df['SECOND_raw'] = None
    base_counts_df['obs1_raw'] = None
    base_counts_df['obs2_raw'] = None
    for i in range(len(base_counts)):
        b1,b2 = top_two_bases[i]
        top_merged,bottom_merged,strand_merged = handle_counts_da(base_counts[i], b1, b2)
        base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'FIRST_merged'] = b1
        base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'SECOND_merged'] = b2
        base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'obs1_merged'] = top_merged[b1] + bottom_merged[b1]
        base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'obs2_merged'] = top_merged[b2] + bottom_merged[b2]
        top_raw,bottom_raw,strand_raw = raw_counts_da(base_counts[i], b1, b2)
        base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'FIRST_raw'] = b1
        base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'SECOND_raw'] = b2
        base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'obs1_raw'] = top_raw[b1] + bottom_raw[b1]
        base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'obs2_raw'] = top_raw[b2] + bottom_raw[b2]
    processed_dfs_MinDups.append(base_counts_df)
merged_top2 = pd.concat(processed_dfs_MinDups)


# identify positions within homopolymer stretches --------------------------------------------------
polymer_len = 4

# replace a base in a seq to include possible seqs of ref and alt alleles
def replace_base(seq, index, new_base):
    if index < 0 or index >= len(seq):
        return(False)
    return(seq[:index] + new_base + seq[index+1:])

ref_fasta = "hg38.fa"
py_fasta = pysam.FastaFile(ref_fasta)

# output homopolymer classifications
merged_top2['Homopolymer_FIRST'] = False
merged_top2['Homopolymer_SECOND'] = False
for row in merged_top2.iterrows():
    pos = row[1]['position']
    first = row[1]['FIRST_merged']
    second = row[1]['SECOND_merged']
    # Subtracting 1 from polymer length to filter for homopolymer that overlaps the position
    seq = py_fasta.fetch('chr3', pos-polymer_len, pos+polymer_len-1) # 0-based, half-open
    first_seq = replace_base(seq, polymer_len-1, first)
    second_seq = replace_base(seq, polymer_len-1, second)
    homop_first = [match.start() for match in re.finditer(first*polymer_len, first_seq)]
    homop_second = [match.start() for match in re.finditer(second*polymer_len, second_seq)]
    if len(homop_first) > 0:
        merged_top2.loc[(merged_top2['Sample'] == row[1]['Sample']) & (merged_top2['position'] == row[1]['position']), 'Homopolymer_FIRST'] = True
    if len(homop_second) > 0:
        merged_top2.loc[(merged_top2['Sample'] == row[1]['Sample']) & (merged_top2['position'] == row[1]['position']), 'Homopolymer_SECOND'] = True

merged_top2.to_csv(f'patient_PIK3CA_top2_basecalls_minDup-{min_dups}.tsv', sep='\t', index=False)

