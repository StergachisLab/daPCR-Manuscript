import pandas as pd
import numpy as np
import os
from glob import glob
import pysam
import re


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


# Obs vs Exp VAF
exp_df = pd.read_csv('expected_VAF.tsv', sep='\t')

# All Consensus Reads --------------------------------
processed_dfs = []
counts_files = glob('data/*/Ex*_bc????_daPCR_baseCounts.tsv')

for c_file in counts_files:
    region = os.path.basename(c_file).split('_')[0]
    mix_string = os.path.basename(c_file).split('_')[1]
    if mix_string == '10K':
        mix_string = 10000
    mix = int(mix_string)
    file_df = exp_df[(exp_df['REGION'] == region) & (exp_df['MIX'] == mix)].copy()
    base_counts_df = pd.read_csv(c_file, sep='\t')
    base_counts_df = base_counts_df[base_counts_df['position'].isin(exp_df['POS'])]
    base_counts = base_counts_df.to_dict(orient='records')
    # placeholder values
    file_df['STRANDS_SUM'] = None
    file_df['REF_OBS_TOP_SUM'] = None
    file_df['ALT_OBS_TOP_SUM'] = None
    file_df['REF_OBS_BOT_SUM'] = None
    file_df['ALT_OBS_BOT_SUM'] = None
    file_df['STRANDS_RAW'] = None
    file_df['REF_OBS_TOP_RAW'] = None
    file_df['ALT_OBS_TOP_RAW'] = None
    file_df['REF_OBS_BOT_RAW'] = None
    file_df['ALT_OBS_BOT_RAW'] = None
    # Base counts summing deaminated bases (ex. C+T on top strand)
    for d in base_counts:
        if d['position'] in list(file_df['POS']):
            exp_row = file_df[(file_df['POS'] == d['position']) & (file_df['MIX'] == mix)]
            ref = exp_row['REF'].iloc[0]
            alt = exp_row['ALT'].iloc[0]
            top,bot,strands = handle_counts_da(d, ref, alt)
            file_df.loc[exp_row.index, 'STRANDS_SUM'] = strands
            if strands == 'both':
                file_df.loc[exp_row.index, 'REF_OBS_TOP_SUM'] = top[ref]
                file_df.loc[exp_row.index, 'ALT_OBS_TOP_SUM'] = top[alt]
                file_df.loc[exp_row.index, 'REF_OBS_BOT_SUM'] = bot[ref]
                file_df.loc[exp_row.index, 'ALT_OBS_BOT_SUM'] = bot[alt]
            elif strands == 'top':
                file_df.loc[exp_row.index, 'REF_OBS_TOP_SUM'] = top[ref]
                file_df.loc[exp_row.index, 'ALT_OBS_TOP_SUM'] = top[alt]
            elif strands == 'bottom':
                file_df.loc[exp_row.index, 'REF_OBS_BOT_SUM'] = bot[ref]
                file_df.loc[exp_row.index, 'ALT_OBS_BOT_SUM'] = bot[alt]
    # Raw base counts (no summing)
    for d in base_counts:
        if d['position'] in list(file_df['POS']):
            exp_row = file_df[(file_df['POS'] == d['position']) & (file_df['MIX'] == mix)]
            ref = exp_row['REF'].iloc[0]
            alt = exp_row['ALT'].iloc[0]
            top,bot,strands = raw_counts_da(d, ref, alt)
            file_df.loc[exp_row.index, 'STRANDS_RAW'] = strands
            if strands == 'both':
                file_df.loc[exp_row.index, 'REF_OBS_TOP_RAW'] = top[ref]
                file_df.loc[exp_row.index, 'ALT_OBS_TOP_RAW'] = top[alt]
                file_df.loc[exp_row.index, 'REF_OBS_BOT_RAW'] = bot[ref]
                file_df.loc[exp_row.index, 'ALT_OBS_BOT_RAW'] = bot[alt]
            elif strands == 'top':
                file_df.loc[exp_row.index, 'REF_OBS_TOP_RAW'] = top[ref]
                file_df.loc[exp_row.index, 'ALT_OBS_TOP_RAW'] = top[alt]
            elif strands == 'bottom':
                file_df.loc[exp_row.index, 'REF_OBS_BOT_RAW'] = bot[ref]
                file_df.loc[exp_row.index, 'ALT_OBS_BOT_RAW'] = bot[alt]
    processed_dfs.append(file_df)

merged = pd.concat(processed_dfs)
merged.to_csv('titration_VAF_obs_vs_exp.tsv', sep='\t', index=False)


# Raw aligned reads ----------------------------------------------------------------
processed_dfs = []
counts_files = glob('data/*/Ex*_AllReads_daPCR_baseCounts.tsv')

for c_file in counts_files:
    region = os.path.basename(c_file).split('_')[0]
    mix_string = os.path.basename(c_file).split('_')[1]
    if mix_string == '10K':
        mix_string = 10000
    mix = int(mix_string)
    file_df = exp_df[(exp_df['REGION'] == region) & (exp_df['MIX'] == mix)].copy()
    base_counts_df = pd.read_csv(c_file, sep='\t')
    base_counts_df = base_counts_df[base_counts_df['position'].isin(exp_df['POS'])]
    base_counts = base_counts_df.to_dict(orient='records')
    # placeholder values
    file_df['STRANDS_SUM'] = None
    file_df['REF_OBS_TOP_SUM'] = None
    file_df['ALT_OBS_TOP_SUM'] = None
    file_df['REF_OBS_BOT_SUM'] = None
    file_df['ALT_OBS_BOT_SUM'] = None
    file_df['STRANDS_RAW'] = None
    file_df['REF_OBS_TOP_RAW'] = None
    file_df['ALT_OBS_TOP_RAW'] = None
    file_df['REF_OBS_BOT_RAW'] = None
    file_df['ALT_OBS_BOT_RAW'] = None
    # Base counts summing deaminated bases (ex. C+T on top strand)
    for d in base_counts:
        if d['position'] in list(file_df['POS']):
            exp_row = file_df[(file_df['POS'] == d['position']) & (file_df['MIX'] == mix)]
            ref = exp_row['REF'].iloc[0]
            alt = exp_row['ALT'].iloc[0]
            top,bot,strands = handle_counts_da(d, ref, alt)
            file_df.loc[exp_row.index, 'STRANDS_SUM'] = strands
            if strands == 'both':
                file_df.loc[exp_row.index, 'REF_OBS_TOP_SUM'] = top[ref]
                file_df.loc[exp_row.index, 'ALT_OBS_TOP_SUM'] = top[alt]
                file_df.loc[exp_row.index, 'REF_OBS_BOT_SUM'] = bot[ref]
                file_df.loc[exp_row.index, 'ALT_OBS_BOT_SUM'] = bot[alt]
            elif strands == 'top':
                file_df.loc[exp_row.index, 'REF_OBS_TOP_SUM'] = top[ref]
                file_df.loc[exp_row.index, 'ALT_OBS_TOP_SUM'] = top[alt]
            elif strands == 'bottom':
                file_df.loc[exp_row.index, 'REF_OBS_BOT_SUM'] = bot[ref]
                file_df.loc[exp_row.index, 'ALT_OBS_BOT_SUM'] = bot[alt]
    # Raw base counts (no summing)
    for d in base_counts:
        if d['position'] in list(file_df['POS']):
            exp_row = file_df[(file_df['POS'] == d['position']) & (file_df['MIX'] == mix)]
            ref = exp_row['REF'].iloc[0]
            alt = exp_row['ALT'].iloc[0]
            top,bot,strands = raw_counts_da(d, ref, alt)
            file_df.loc[exp_row.index, 'STRANDS_RAW'] = strands
            if strands == 'both':
                file_df.loc[exp_row.index, 'REF_OBS_TOP_RAW'] = top[ref]
                file_df.loc[exp_row.index, 'ALT_OBS_TOP_RAW'] = top[alt]
                file_df.loc[exp_row.index, 'REF_OBS_BOT_RAW'] = bot[ref]
                file_df.loc[exp_row.index, 'ALT_OBS_BOT_RAW'] = bot[alt]
            elif strands == 'top':
                file_df.loc[exp_row.index, 'REF_OBS_TOP_RAW'] = top[ref]
                file_df.loc[exp_row.index, 'ALT_OBS_TOP_RAW'] = top[alt]
            elif strands == 'bottom':
                file_df.loc[exp_row.index, 'REF_OBS_BOT_RAW'] = bot[ref]
                file_df.loc[exp_row.index, 'ALT_OBS_BOT_RAW'] = bot[alt]
    processed_dfs.append(file_df)

merged = pd.concat(processed_dfs)
merged.to_csv('titration_VAF_obs_vs_exp_rawAligned.tsv', sep='\t', index=False)


# MinDup Consensus reads ----------------------------------------------------------------
min_dups = 3

processed_dfs = []
counts_files = glob(f'data/*/Ex*_bc????_daPCR_baseCounts_minDup-{min_dups}.tsv')

for c_file in counts_files:
    region = os.path.basename(c_file).split('_')[0]
    mix_string = os.path.basename(c_file).split('_')[1]
    if mix_string == '10K':
        mix_string = 10000
    mix = int(mix_string)
    file_df = exp_df[(exp_df['REGION'] == region) & (exp_df['MIX'] == mix)].copy()
    base_counts_df = pd.read_csv(c_file, sep='\t')
    base_counts_df = base_counts_df[base_counts_df['position'].isin(exp_df['POS'])]
    base_counts = base_counts_df.to_dict(orient='records')
    # placeholder values
    file_df['STRANDS_SUM'] = None
    file_df['REF_OBS_TOP_SUM'] = None
    file_df['ALT_OBS_TOP_SUM'] = None
    file_df['REF_OBS_BOT_SUM'] = None
    file_df['ALT_OBS_BOT_SUM'] = None
    file_df['STRANDS_RAW'] = None
    file_df['REF_OBS_TOP_RAW'] = None
    file_df['ALT_OBS_TOP_RAW'] = None
    file_df['REF_OBS_BOT_RAW'] = None
    file_df['ALT_OBS_BOT_RAW'] = None
    # Base counts summing deaminated bases (ex. C+T on top strand)
    for d in base_counts:
        if d['position'] in list(file_df['POS']):
            exp_row = file_df[(file_df['POS'] == d['position']) & (file_df['MIX'] == mix)]
            ref = exp_row['REF'].iloc[0]
            alt = exp_row['ALT'].iloc[0]
            top,bot,strands = handle_counts_da(d, ref, alt)
            file_df.loc[exp_row.index, 'STRANDS_SUM'] = strands
            if strands == 'both':
                file_df.loc[exp_row.index, 'REF_OBS_TOP_SUM'] = top[ref]
                file_df.loc[exp_row.index, 'ALT_OBS_TOP_SUM'] = top[alt]
                file_df.loc[exp_row.index, 'REF_OBS_BOT_SUM'] = bot[ref]
                file_df.loc[exp_row.index, 'ALT_OBS_BOT_SUM'] = bot[alt]
            elif strands == 'top':
                file_df.loc[exp_row.index, 'REF_OBS_TOP_SUM'] = top[ref]
                file_df.loc[exp_row.index, 'ALT_OBS_TOP_SUM'] = top[alt]
            elif strands == 'bottom':
                file_df.loc[exp_row.index, 'REF_OBS_BOT_SUM'] = bot[ref]
                file_df.loc[exp_row.index, 'ALT_OBS_BOT_SUM'] = bot[alt]
    # Raw base counts (no summing)
    for d in base_counts:
        if d['position'] in list(file_df['POS']):
            exp_row = file_df[(file_df['POS'] == d['position']) & (file_df['MIX'] == mix)]
            ref = exp_row['REF'].iloc[0]
            alt = exp_row['ALT'].iloc[0]
            top,bot,strands = raw_counts_da(d, ref, alt)
            file_df.loc[exp_row.index, 'STRANDS_RAW'] = strands
            if strands == 'both':
                file_df.loc[exp_row.index, 'REF_OBS_TOP_RAW'] = top[ref]
                file_df.loc[exp_row.index, 'ALT_OBS_TOP_RAW'] = top[alt]
                file_df.loc[exp_row.index, 'REF_OBS_BOT_RAW'] = bot[ref]
                file_df.loc[exp_row.index, 'ALT_OBS_BOT_RAW'] = bot[alt]
            elif strands == 'top':
                file_df.loc[exp_row.index, 'REF_OBS_TOP_RAW'] = top[ref]
                file_df.loc[exp_row.index, 'ALT_OBS_TOP_RAW'] = top[alt]
            elif strands == 'bottom':
                file_df.loc[exp_row.index, 'REF_OBS_BOT_RAW'] = bot[ref]
                file_df.loc[exp_row.index, 'ALT_OBS_BOT_RAW'] = bot[alt]
    processed_dfs.append(file_df)

merged = pd.concat(processed_dfs)
merged.to_csv(f'titration_VAF_obs_vs_exp_minDup-{min_dups}.tsv', sep='\t', index=False)


# identify positions within homopolymer stretches --------------------------------------------------
polymer_len = 4

# replace a base in a seq to include possible seqs of ref and alt alleles
def replace_base(seq, index, new_base):
    if index < 0 or index >= len(seq):
        return(False)
    return(seq[:index] + new_base + seq[index+1:])

ref_fasta = "hg38.fa"
py_fasta = pysam.FastaFile(ref_fasta)


# Include all bases to identify false positives --------------------------------------------------

# Exon 9 vs 20 coordinates
reg_pos = {'Ex9':set([i for i in range(179214924+1,179218918+1)]), 'Ex20':set([i for i in range(179229955+1,179234791+1)])}

# Consensus Reads Top2 -----------------------------------------------
processed_dfs_all_bases = []
counts_files = glob('data/*/Ex*_bc????_daPCR_baseCounts.tsv')

for c_file in counts_files:
    region = os.path.basename(c_file).split('_')[0]
    mix = os.path.basename(c_file).split('_')[1]
    base_counts_df_raw = pd.read_csv(c_file, sep='\t')
    base_counts_df_raw['REGION'] = region
    base_counts_df_raw['MIX'] = mix
    base_counts_df = base_counts_df_raw[(base_counts_df_raw['position'].isin(reg_pos[region])) & (base_counts_df_raw['MIX'] == mix)].copy()
    base_counts_df['Exp_Var'] = np.where(base_counts_df['position'].isin(exp_df['POS']), True, False)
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
    base_counts_df['FIRST'] = None
    base_counts_df['SECOND'] = None
    base_counts_df['obs1'] = None
    base_counts_df['obs2'] = None
    base_counts_df['total_valid_basecalls'] = None # count the total basecalls per valid strand for absolute quantification of obs2 frequency
    for i in range(len(base_counts)):
        b1,b2 = top_two_bases[i]
        top,bottom,strand = handle_counts_da(base_counts[i], b1, b2)
        base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'FIRST'] = b1
        base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'SECOND'] = b2
        base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'obs1'] = top[b1] + bottom[b1]
        base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'obs2'] = top[b2] + bottom[b2]
        if strand == 'both':
            base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'total_valid_basecalls'] = base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'top_A':'bottom_T'].values.sum()
        elif strand == 'top':
            base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'total_valid_basecalls'] = base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'top_A':'top_T'].values.sum()
        elif strand == 'bottom':
            base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'total_valid_basecalls'] = base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'bottom_A':'bottom_T'].values.sum()
    processed_dfs_all_bases.append(base_counts_df)

merged2 = pd.concat(processed_dfs_all_bases)

# output homopolymer classifications
merged2['Homopolymer_FIRST'] = False
merged2['Homopolymer_SECOND'] = False
for row in merged2.iterrows():
    pos = row[1]['position']
    first = row[1]['FIRST']
    second = row[1]['SECOND']
    # Subtracting 1 from polymer length to filter for homopolymer that overlaps the position
    seq = py_fasta.fetch('chr3', pos-polymer_len, pos+polymer_len-1) # 0-based, half-open
    first_seq = replace_base(seq, polymer_len-1, first)
    second_seq = replace_base(seq, polymer_len-1, second)
    homop_first = [match.start() for match in re.finditer(first*polymer_len, first_seq)]
    homop_second = [match.start() for match in re.finditer(second*polymer_len, second_seq)]
    if len(homop_first) > 0:
        merged2.loc[(merged2['MIX'] == row[1]['MIX']) & (merged2['position'] == row[1]['position']), 'Homopolymer_FIRST'] = True
    if len(homop_second) > 0:
        merged2.loc[(merged2['MIX'] == row[1]['MIX']) & (merged2['position'] == row[1]['position']), 'Homopolymer_SECOND'] = True

merged2.to_csv('titration_all_positions_top2_variants.tsv', sep='\t', index=False)


# Raw Reads Top2 --------------------------------------------------
processed_dfs_all_bases_raw = []
counts_files = glob('data/*/Ex*_AllReads_daPCR_baseCounts.tsv')

for c_file in counts_files:
    region = os.path.basename(c_file).split('_')[0]
    mix = os.path.basename(c_file).split('_')[1]
    base_counts_df_raw = pd.read_csv(c_file, sep='\t')
    base_counts_df_raw['REGION'] = region
    base_counts_df_raw['MIX'] = mix
    base_counts_df = base_counts_df_raw[(base_counts_df_raw['position'].isin(reg_pos[region])) & (base_counts_df_raw['MIX'] == mix)].copy()
    base_counts_df['Exp_Var'] = np.where(base_counts_df['position'].isin(exp_df['POS']), True, False)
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
    base_counts_df['FIRST'] = None
    base_counts_df['SECOND'] = None
    base_counts_df['obs1'] = None
    base_counts_df['obs2'] = None
    base_counts_df['total_valid_basecalls'] = None # count the total basecalls per valid strand for absolute quantification of obs2 frequency
    for i in range(len(base_counts)):
        b1,b2 = top_two_bases[i]
        top,bottom,strand = handle_counts_da(base_counts[i], b1, b2)
        base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'FIRST'] = b1
        base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'SECOND'] = b2
        base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'obs1'] = top[b1] + bottom[b1]
        base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'obs2'] = top[b2] + bottom[b2]
        if strand == 'both':
            base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'total_valid_basecalls'] = base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'top_A':'bottom_T'].values.sum()
        elif strand == 'top':
            base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'total_valid_basecalls'] = base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'top_A':'top_T'].values.sum()
        elif strand == 'bottom':
            base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'total_valid_basecalls'] = base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'bottom_A':'bottom_T'].values.sum()
    processed_dfs_all_bases_raw.append(base_counts_df)

merged3 = pd.concat(processed_dfs_all_bases_raw)

# output homopolymer classifications
merged3['Homopolymer_FIRST'] = False
merged3['Homopolymer_SECOND'] = False
for row in merged3.iterrows():
    pos = row[1]['position']
    first = row[1]['FIRST']
    second = row[1]['SECOND']
    # Subtracting 1 from polymer length to filter for homopolymer that overlaps the position
    seq = py_fasta.fetch('chr3', pos-polymer_len, pos+polymer_len-1) # 0-based, half-open
    first_seq = replace_base(seq, polymer_len-1, first)
    second_seq = replace_base(seq, polymer_len-1, second)
    homop_first = [match.start() for match in re.finditer(first*polymer_len, first_seq)]
    homop_second = [match.start() for match in re.finditer(second*polymer_len, second_seq)]
    if len(homop_first) > 0:
        merged3.loc[(merged2['MIX'] == row[1]['MIX']) & (merged3['position'] == row[1]['position']), 'Homopolymer_FIRST'] = True
    if len(homop_second) > 0:
        merged3.loc[(merged2['MIX'] == row[1]['MIX']) & (merged3['position'] == row[1]['position']), 'Homopolymer_SECOND'] = True

merged3.to_csv('titration_all_positions_top2_variants_rawAligned.tsv', sep='\t', index=False)


# MinDup Consensus Reads Top2 -------------------------------------------
processed_dfs_MinDups = []
counts_files = glob(f'data/*/Ex*_bc????_daPCR_baseCounts_minDup-{min_dups}.tsv')

for c_file in counts_files:
    region = os.path.basename(c_file).split('_')[0]
    mix = os.path.basename(c_file).split('_')[1]
    base_counts_df_raw = pd.read_csv(c_file, sep='\t')
    base_counts_df_raw['REGION'] = region
    base_counts_df_raw['MIX'] = mix
    base_counts_df = base_counts_df_raw[(base_counts_df_raw['position'].isin(reg_pos[region])) & (base_counts_df_raw['MIX'] == mix)].copy()
    base_counts_df['Exp_Var'] = np.where(base_counts_df['position'].isin(exp_df['POS']), True, False)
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
    base_counts_df['FIRST'] = None
    base_counts_df['SECOND'] = None
    base_counts_df['obs1'] = None
    base_counts_df['obs2'] = None
    base_counts_df['total_valid_basecalls'] = None # count the total basecalls per valid strand for absolute quantification of obs2 frequency
    for i in range(len(base_counts)):
        b1,b2 = top_two_bases[i]
        top,bottom,strand = handle_counts_da(base_counts[i], b1, b2)
        base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'FIRST'] = b1
        base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'SECOND'] = b2
        base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'obs1'] = top[b1] + bottom[b1]
        base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'obs2'] = top[b2] + bottom[b2]
        if strand == 'both':
            base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'total_valid_basecalls'] = base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'top_A':'bottom_T'].values.sum()
        elif strand == 'top':
            base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'total_valid_basecalls'] = base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'top_A':'top_T'].values.sum()
        elif strand == 'bottom':
            base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'total_valid_basecalls'] = base_counts_df.loc[base_counts_df['position'] == base_counts[i]['position'], 'bottom_A':'bottom_T'].values.sum()
    processed_dfs_MinDups.append(base_counts_df)

merged2 = pd.concat(processed_dfs_MinDups)

# output homopolymer classifications
merged2['Homopolymer_FIRST'] = False
merged2['Homopolymer_SECOND'] = False
for row in merged2.iterrows():
    pos = row[1]['position']
    first = row[1]['FIRST']
    second = row[1]['SECOND']
    # Subtracting 1 from polymer length to filter for homopolymer that overlaps the position
    seq = py_fasta.fetch('chr3', pos-polymer_len, pos+polymer_len-1) # 0-based, half-open
    first_seq = replace_base(seq, polymer_len-1, first)
    second_seq = replace_base(seq, polymer_len-1, second)
    homop_first = [match.start() for match in re.finditer(first*polymer_len, first_seq)]
    homop_second = [match.start() for match in re.finditer(second*polymer_len, second_seq)]
    if len(homop_first) > 0:
        merged2.loc[(merged2['MIX'] == row[1]['MIX']) & (merged2['position'] == row[1]['position']), 'Homopolymer_FIRST'] = True
    if len(homop_second) > 0:
        merged2.loc[(merged2['MIX'] == row[1]['MIX']) & (merged2['position'] == row[1]['position']), 'Homopolymer_SECOND'] = True

merged2.to_csv(f'titration_all_positions_top2_variants_minDup-{min_dups}.tsv', sep='\t', index=False)


# Calculate per-base error rates --------------------------------------------------------------------

counts_files_Raw = glob('data/*/Ex*_AllReads_daPCR_baseCounts.tsv') # Raw reads
counts_files_Consensus = glob('data/*/Ex*_AllReads_daPCR_baseCounts.tsv') # Consensus
counts_files_ThreeDups = glob(f'data/*/Ex*_bc????_daPCR_baseCounts_minDup-3.tsv') # Min 3 Dups

homo_pol_df = pd.read_csv('titration_all_positions_top2_variants_rawAligned.tsv', sep='\t', low_memory=False)
ref_homop_pos = homo_pol_df[homo_pol_df['Homopolymer_FIRST'] == True]['position'].values
either_homop_pos = homo_pol_df[(homo_pol_df['Homopolymer_FIRST'] == True) | (homo_pol_df['Homopolymer_SECOND'] == True)]['position'].values

file_lists = [counts_files_Raw, counts_files_Consensus, counts_files_ThreeDups]
prefixes = ['raw_alignments','consensus_all','consensus_min3Dups']

out_rows = [] # prefix, included_positions, total_counts, ref_counts, alt_counts, alt_rate
for i in range(len(file_lists)):
    prefix = prefixes[i]
    processed_dfs = []
    for c_file in file_lists[i]:
        region = os.path.basename(c_file).split('_')[0]
        mix = os.path.basename(c_file).split('_')[1]
        base_counts_df_raw = pd.read_csv(c_file, sep='\t')
        base_counts_df_raw['REGION'] = region
        base_counts_df_raw['MIX'] = mix
        base_counts_df = base_counts_df_raw[(base_counts_df_raw['position'].isin(reg_pos[region])) & (base_counts_df_raw['MIX'] == mix)].copy()
        base_counts_df['Exp_Var'] = np.where(base_counts_df['position'].isin(exp_df['POS']), True, False)
        base_counts = base_counts_df.to_dict(orient='records')
        # both strands
        base_counts_df.loc[base_counts_df['valid_strands'] == 'both', 'total_A'] = base_counts_df[base_counts_df['valid_strands'] == 'both']['top_A'] + base_counts_df[base_counts_df['valid_strands'] == 'both']['bottom_A']
        base_counts_df.loc[base_counts_df['valid_strands'] == 'both', 'total_C'] = base_counts_df[base_counts_df['valid_strands'] == 'both']['top_C'] + base_counts_df[base_counts_df['valid_strands'] == 'both']['bottom_C']
        base_counts_df.loc[base_counts_df['valid_strands'] == 'both', 'total_G'] = base_counts_df[base_counts_df['valid_strands'] == 'both']['top_G'] + base_counts_df[base_counts_df['valid_strands'] == 'both']['bottom_G']
        base_counts_df.loc[base_counts_df['valid_strands'] == 'both', 'total_T'] = base_counts_df[base_counts_df['valid_strands'] == 'both']['top_T'] + base_counts_df[base_counts_df['valid_strands'] == 'both']['bottom_T']
        # top only (G base)
        base_counts_df.loc[base_counts_df['valid_strands'] == 'top', 'total_A'] = base_counts_df[base_counts_df['valid_strands'] == 'top']['top_A']
        base_counts_df.loc[base_counts_df['valid_strands'] == 'top', 'total_G'] = base_counts_df[base_counts_df['valid_strands'] == 'top']['top_G']
        base_counts_df.loc[base_counts_df['valid_strands'] == 'top', 'total_C'] = base_counts_df[base_counts_df['valid_strands'] == 'top']['bottom_C']
        base_counts_df.loc[base_counts_df['valid_strands'] == 'top', 'total_T'] = base_counts_df[base_counts_df['valid_strands'] == 'top']['bottom_T']
        # bottom only (C base)
        base_counts_df.loc[base_counts_df['valid_strands'] == 'bottom', 'total_C'] = base_counts_df[base_counts_df['valid_strands'] == 'bottom']['bottom_C']
        base_counts_df.loc[base_counts_df['valid_strands'] == 'bottom', 'total_T'] = base_counts_df[base_counts_df['valid_strands'] == 'bottom']['bottom_T']
        base_counts_df.loc[base_counts_df['valid_strands'] == 'bottom', 'total_A'] = base_counts_df[base_counts_df['valid_strands'] == 'bottom']['top_A']
        base_counts_df.loc[base_counts_df['valid_strands'] == 'bottom', 'total_G'] = base_counts_df[base_counts_df['valid_strands'] == 'bottom']['top_G']
        processed_dfs.append(base_counts_df)
    merged = pd.concat(processed_dfs)
    merged = merged[(merged[['total_A','total_C','total_G','total_T']].sum(1)) > 1000]
    # Count bases
    ref_counts = []
    non_ref_counts = []
    for row in merged.iterrows():
        ref_b = row[1]['ref_base']
        ref_c = row[1][f'total_{ref_b}']
        ref_counts.append(ref_c)
        non_ref_counts.append(row[1][['total_A','total_C','total_G','total_T']].sum() - ref_c)
    merged['ref_counts'] = ref_counts
    merged['non_ref_counts'] = non_ref_counts
    merged['Homopolymer_Ref'] = False
    merged.loc[merged['position'].isin(ref_homop_pos), 'Homopolymer_Ref'] = True
    merged['Homopolymer_Top2'] = False
    merged.loc[merged['position'].isin(either_homop_pos), 'Homopolymer_Top2'] = True
    # All bases
    ref_counts_all = merged['ref_counts'].sum()
    alt_counts_all = merged['non_ref_counts'].sum()
    frac_all = alt_counts_all / (ref_counts_all + alt_counts_all)
    out_rows.append([prefix, 'all_positions', ref_counts_all+alt_counts_all, ref_counts_all, alt_counts_all, frac_all])
    # Non-variant bases
    non_exp = merged[merged['Exp_Var'] == False]
    ref_counts_non_exp = non_exp['ref_counts'].sum()
    alt_counts_non_exp = non_exp['non_ref_counts'].sum()
    frac_non_exp = alt_counts_non_exp / (ref_counts_non_exp + alt_counts_non_exp)
    out_rows.append([prefix, 'non_SNPs', alt_counts_non_exp+ref_counts_non_exp, ref_counts_non_exp, alt_counts_non_exp, frac_non_exp])
    # Non-variant + Putative somatic SNV bases
    non_exp_non_somatic = merged[(merged['Exp_Var'] == False) & (merged['position'] != 179233006)]
    ref_counts_non_exp_som = non_exp_non_somatic['ref_counts'].sum()
    alt_counts_non_exp_som = non_exp_non_somatic['non_ref_counts'].sum()
    frac_non_exp_som = alt_counts_non_exp_som / (ref_counts_non_exp_som + alt_counts_non_exp_som)
    out_rows.append([prefix, 'non_SNP_and_Somatic', alt_counts_non_exp_som+ref_counts_non_exp_som, ref_counts_non_exp_som, alt_counts_non_exp_som, frac_non_exp_som])
    # No homopolymer in Ref base
    no_homopol = non_exp_non_somatic[non_exp_non_somatic['Homopolymer_Ref'] == False]
    ref_counts_no_homopol = no_homopol['ref_counts'].sum()
    alt_counts_no_homopol = no_homopol['non_ref_counts'].sum()
    frac_non_no_homopol = alt_counts_no_homopol / (ref_counts_no_homopol + alt_counts_no_homopol)
    out_rows.append([prefix, 'non_Ref_HomoPol', alt_counts_no_homopol+ref_counts_no_homopol, ref_counts_no_homopol, alt_counts_no_homopol, frac_non_no_homopol])
    # No homopolymer in either of the Top2 basecalls
    no_homopol = non_exp_non_somatic[non_exp_non_somatic['Homopolymer_Top2'] == False]
    ref_counts_no_homopol = no_homopol['ref_counts'].sum()
    alt_counts_no_homopol = no_homopol['non_ref_counts'].sum()
    frac_non_no_homopol = alt_counts_no_homopol / (ref_counts_no_homopol + alt_counts_no_homopol)
    out_rows.append([prefix, 'non_Top2_HomoPol', alt_counts_no_homopol+ref_counts_no_homopol, ref_counts_no_homopol, alt_counts_no_homopol, frac_non_no_homopol])

error_rate_df = pd.DataFrame(out_rows, columns=['read_set', 'included_positions', 'total_counts', 'ref_counts', 'alt_counts', 'alt_rate'])
error_rate_df.to_csv('error_rate_overall.tsv', sep='\t', index=False)

