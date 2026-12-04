import pandas as pd
import numpy as np
import os
from glob import glob
import pysam
import re
import csv


""" Phase consensus reads with minimum of 3 duplicates for the 1:10,000 mixture. """


regions_bed = 'PIK3CA_regions.bed'

hg_filt_vcf = 'HG002_PIK3CA_regions.vcf'
gm_filt_vcf = 'GM12878_PIK3CA_regions.vcf'

vcf_header = ['CHROM','POS','ID','REF','ALT','QUAL','FILTER','INFO','FORMAT','SAMPLE']

hg_df = pd.read_csv(hg_filt_vcf, sep='\t', names = vcf_header)
hg_df[['PAT', 'MAT']] = hg_df['SAMPLE'].str.split(':').str[0].replace('/','|', regex=True).str.split('|', expand=True).astype(int)
hg_df = hg_df[(hg_df['FILTER'] == 'PASS') & (hg_df['REF'].str.len() == 1) & (hg_df['ALT'].str.len() == 1)] # Filter for passing SNVs
hg_df['HG_PAT'] = np.where(hg_df['PAT'] == 0, hg_df['REF'], hg_df['ALT'])
hg_df['HG_MAT'] = np.where(hg_df['MAT'] == 0, hg_df['REF'], hg_df['ALT'])
hg_df['HG_VAF'] = hg_df['SAMPLE'].str.split(':').str[4].astype(float)

gm_df = pd.read_csv(gm_filt_vcf, sep='\t', names = vcf_header)
gm_df[['PAT', 'MAT']] = gm_df['SAMPLE'].str.split(':').str[0].replace('/','|', regex=True).str.split('|', expand=True).astype(int)
gm_df = gm_df[(gm_df['FILTER'] == 'PASS') & (gm_df['REF'].str.len() == 1) & (gm_df['ALT'].str.len() == 1)] # Filter for passing SNVs
gm_df['GM_PAT'] = np.where(gm_df['PAT'] == 0, gm_df['REF'], gm_df['ALT'])
gm_df['GM_MAT'] = np.where(gm_df['MAT'] == 0, gm_df['REF'], gm_df['ALT'])
gm_df['GM_VAF'] = gm_df['SAMPLE'].str.split(':').str[4].astype(float)


mdf = gm_df[['CHROM','POS','REF','ALT','GM_PAT','GM_MAT','GM_VAF']].merge(hg_df[['CHROM','POS','REF','ALT','HG_PAT','HG_MAT','HG_VAF']], how='outer')

# Replace missing values with REF bases
mdf['HG_PAT'] = mdf['HG_PAT'].fillna(mdf['REF'])
mdf['HG_MAT'] = mdf['HG_MAT'].fillna(mdf['REF'])
mdf['GM_PAT'] = mdf['GM_PAT'].fillna(mdf['REF'])
mdf['GM_MAT'] = mdf['GM_MAT'].fillna(mdf['REF'])
mdf['HG_VAF'] = mdf['HG_VAF'].fillna(0)
mdf['GM_VAF'] = mdf['GM_VAF'].fillna(0)

hg_pat_calls = ''.join(mdf['HG_PAT'])
hg_mat_calls = ''.join(mdf['HG_MAT'])
gm_pat_calls = ''.join(mdf['GM_PAT'])
gm_mat_calls = ''.join(mdf['GM_MAT'])

hg_pat_calls_9 = hg_pat_calls[:8]
hg_mat_calls_9 = hg_mat_calls[:8]
gm_pat_calls_9 = gm_pat_calls[:8]
gm_mat_calls_9 = gm_mat_calls[:8]

hg_pat_calls_20 = hg_pat_calls[8:]
hg_mat_calls_20 = hg_mat_calls[8:]
gm_pat_calls_20 = gm_pat_calls[8:]
gm_mat_calls_20 = gm_mat_calls[8:]


# Exon 9 - TOP
    # Phase HG MAT & GM MAT

# Exon 9 - BOTTOM
    # Phase ALL

# Exon 20 - TOP
    # Phase GM MAT ONLY!!!!

# Exon 20 - BOTTOM
    # Phase HG MAT & GM MAT


# Attempt to phase reads based on EXACT matches to one of the haplotypes using all VCF positions --------------------------------

top_exon9 = mdf[(mdf['POS'] > 179214924) & (mdf['POS'] <= 179218918) & (mdf['HG_MAT'] != mdf['GM_MAT']) & (mdf['HG_MAT'].isin(['G','A']) | mdf['GM_MAT'].isin(['G','A']))]
top_HG_mat_calls_9 = {pos:bcall for pos,bcall in zip(top_exon9['POS'], top_exon9['HG_MAT'])}
top_GM_mat_calls_9 = {pos:bcall for pos,bcall in zip(top_exon9['POS'], top_exon9['GM_MAT'])}

bottom_exon9 = mdf[(mdf['POS'] > 179214924) & (mdf['POS'] <= 179218918) & (mdf['HG_MAT'] != mdf['GM_MAT']) & (mdf['HG_MAT'].isin(['C','T']) | mdf['GM_MAT'].isin(['C','T']))]
bottom_HG_pat_calls_9 = {pos:bcall for pos,bcall in zip(bottom_exon9['POS'], bottom_exon9['HG_PAT'])}
bottom_HG_mat_calls_9 = {pos:bcall for pos,bcall in zip(bottom_exon9['POS'], bottom_exon9['HG_MAT'])}
bottom_GM_pat_calls_9 = {pos:bcall for pos,bcall in zip(bottom_exon9['POS'], bottom_exon9['GM_PAT'])}
bottom_GM_mat_calls_9 = {pos:bcall for pos,bcall in zip(bottom_exon9['POS'], bottom_exon9['GM_MAT'])}

top_exon20 = mdf[(mdf['POS'] > 179229955) & (mdf['POS'] <= 179234791) & (mdf['HG_MAT'] != mdf['GM_MAT']) & (mdf['HG_MAT'].isin(['G','A']) | mdf['GM_MAT'].isin(['G','A']))]
top_GM_mat_calls_20 = {pos:bcall for pos,bcall in zip(top_exon20['POS'], top_exon20['GM_MAT'])}

bottom_exon20 = mdf[(mdf['POS'] > 179229955) & (mdf['POS'] <= 179234791) & (mdf['HG_MAT'] != mdf['GM_MAT']) & (mdf['HG_MAT'].isin(['C','T']) | mdf['GM_MAT'].isin(['C','T']))]
bottom_HG_mat_calls_20 = {pos:bcall for pos,bcall in zip(bottom_exon20['POS'], bottom_exon20['HG_MAT'])}
bottom_GM_mat_calls_20 = {pos:bcall for pos,bcall in zip(bottom_exon20['POS'], bottom_exon20['GM_MAT'])}

# bases to check in consensus reads
ex9_pos = mdf[(mdf['POS'] > 179214924) & (mdf['POS'] <= 179218918)]['POS'].tolist()
ex20_pos = mdf[(mdf['POS'] > 179229955) & (mdf['POS'] <= 179234791)]['POS'].tolist()


# Phase Consensus Reads --------------------------------------------------

min_dups = 3

ex9_top_cons_bam = 'data/Ex9_10K_PS01139_bc2005/Ex9_10K_PS01139_bc2005_pbdup_TOP.consensus_aligned.bam'
ex9_bottom_cons_bam = 'data/Ex9_10K_PS01139_bc2005/Ex9_10K_PS01139_bc2005_pbdup_BOTTOM.consensus_aligned.bam'
ex20_top_cons_bam = 'data/Ex20_10K_PS01144_bc2010/Ex20_10K_PS01144_bc2010_pbdup_TOP.consensus_aligned.bam'
ex20_bottom_cons_bam = 'data/Ex20_10K_PS01144_bc2010/Ex20_10K_PS01144_bc2010_pbdup_BOTTOM.consensus_aligned.bam'


# EXON 9
ex9_top_HP = []
py_ex9_top_cons_bam = pysam.AlignmentFile(ex9_top_cons_bam, "rb")
for read in py_ex9_top_cons_bam.fetch():
    if read.is_secondary == False and read.is_supplementary == False:
        dup_count = read.get_tag('dc')
        if dup_count >= min_dups:
            seq = read.seq
            pair = read.get_aligned_pairs(matches_only=False, with_seq=True)
            read_bcalls = {p:None for p in ex9_pos}
            for pos in pair:
                if pos[0] != None and pos[1] != None: # ignore insertions & deletions
                    mcoord = pos[0]
                    ref_coord = pos[1] + 1
                    ref_base = pos[2].upper()
                    read_base = seq[mcoord]
                    # record read basecalls at each VCF position
                    if ref_coord in read_bcalls.keys():
                        read_bcalls[ref_coord] = read_base
            # Assign phase based on basecall combinations
            HG_MAT = True
            GM_MAT = True
            for p,bcall in top_HG_mat_calls_9.items():
                if bcall == 'C':
                    valid_bases = ['C','T']
                else:
                    valid_bases = [bcall]
                if read_bcalls[p] not in valid_bases:
                    HG_MAT = False
                    break
            for p,bcall in top_GM_mat_calls_9.items():
                if bcall == 'C':
                    valid_bases = ['C','T']
                else:
                    valid_bases = [bcall]
                if read_bcalls[p] not in valid_bases:
                    GM_MAT = False
                    break
            if [HG_MAT, GM_MAT].count(True) != 1:
                ex9_top_HP.append([read.qname,'Unphased'])
            elif GM_MAT == True:
                ex9_top_HP.append([read.qname,'GM12878_Maternal'])
            elif HG_MAT == True:
                ex9_top_HP.append([read.qname,'HG002_Maternal'])
py_ex9_top_cons_bam.close()

ex9_bottom_HP = []
py_ex9_bottom_cons_bam = pysam.AlignmentFile(ex9_bottom_cons_bam, "rb")
for read in py_ex9_bottom_cons_bam.fetch():
    if read.is_secondary == False and read.is_supplementary == False:
        dup_count = read.get_tag('dc')
        if dup_count >= min_dups:
            seq = read.seq
            pair = read.get_aligned_pairs(matches_only=False, with_seq=True)
            read_bcalls = {p:None for p in ex9_pos}
            for pos in pair:
                if pos[0] != None and pos[1] != None: # ignore insertions & deletions
                    mcoord = pos[0]
                    ref_coord = pos[1] + 1
                    ref_base = pos[2].upper()
                    read_base = seq[mcoord]
                    # record read basecalls at each VCF position
                    if ref_coord in read_bcalls.keys():
                        read_bcalls[ref_coord] = read_base
            # Assign phase based on basecall combinations
            HG_PAT = True
            HG_MAT = True
            GM_PAT = True
            GM_MAT = True
            for p,bcall in bottom_HG_pat_calls_9.items():
                if bcall == 'G':
                    valid_bases = ['G','A']
                else:
                    valid_bases = [bcall]
                if read_bcalls[p] not in valid_bases:
                    HG_PAT = False
                    break
            for p,bcall in bottom_HG_mat_calls_9.items():
                if bcall == 'G':
                    valid_bases = ['G','A']
                else:
                    valid_bases = [bcall]
                if read_bcalls[p] not in valid_bases:
                    HG_MAT = False
                    break
            for p,bcall in bottom_GM_pat_calls_9.items():
                if bcall == 'G':
                    valid_bases = ['G','A']
                else:
                    valid_bases = [bcall]
                if read_bcalls[p] not in valid_bases:
                    GM_PAT = False
                    break
            for p,bcall in bottom_GM_mat_calls_9.items():
                if bcall == 'G':
                    valid_bases = ['G','A']
                else:
                    valid_bases = [bcall]
                if read_bcalls[p] not in valid_bases:
                    GM_MAT = False
                    break
            if [HG_PAT, HG_MAT, GM_PAT, GM_MAT].count(True) != 1:
                ex9_bottom_HP.append([read.qname,'Unphased'])
            elif GM_PAT == True:
                ex9_bottom_HP.append([read.qname,'GM12878_Paternal'])
            elif GM_MAT == True:
                ex9_bottom_HP.append([read.qname,'GM12878_Maternal'])
            elif HG_PAT == True:
                ex9_bottom_HP.append([read.qname,'HG002_Paternal'])
            elif HG_MAT == True:
                ex9_bottom_HP.append([read.qname,'HG002_Maternal'])
py_ex9_bottom_cons_bam.close()

ex9_top_df = pd.DataFrame(ex9_top_HP, columns = ['ZMW','Haplotype'])
ex9_top_df['Haplotype'].value_counts()
ex9_bottom_df = pd.DataFrame(ex9_bottom_HP, columns = ['ZMW','Haplotype'])
ex9_bottom_df['Haplotype'].value_counts()


# EXON 20
ex20_top_HP = []
py_ex20_top_cons_bam = pysam.AlignmentFile(ex20_top_cons_bam, "rb")
for read in py_ex20_top_cons_bam.fetch():
    if read.is_secondary == False and read.is_supplementary == False:
        dup_count = read.get_tag('dc')
        if dup_count >= min_dups:
            seq = read.seq
            pair = read.get_aligned_pairs(matches_only=False, with_seq=True)
            read_bcalls = {p:None for p in ex20_pos}
            for pos in pair:
                if pos[0] != None and pos[1] != None: # ignore insertions & deletions
                    mcoord = pos[0]
                    ref_coord = pos[1] + 1
                    ref_base = pos[2].upper()
                    read_base = seq[mcoord]
                    # record read basecalls at each VCF position
                    if ref_coord in read_bcalls.keys():
                        read_bcalls[ref_coord] = read_base
            # Assign phase based on basecall combinations
            GM_MAT = True
            for p,bcall in top_GM_mat_calls_20.items():
                if bcall == 'C':
                    valid_bases = ['C','T']
                else:
                    valid_bases = [bcall]
                if read_bcalls[p] not in valid_bases:
                    GM_MAT = False
                    break
            if GM_MAT == False:
                ex20_top_HP.append([read.qname,'Unphased'])
            else:
                ex20_top_HP.append([read.qname,'GM12878_Maternal'])
py_ex20_top_cons_bam.close()


ex20_bottom_HP = []
py_ex20_bottom_cons_bam = pysam.AlignmentFile(ex20_bottom_cons_bam, "rb")
for read in py_ex20_bottom_cons_bam.fetch():
    if read.is_secondary == False and read.is_supplementary == False:
        dup_count = read.get_tag('dc')
        if dup_count >= min_dups:
            seq = read.seq
            pair = read.get_aligned_pairs(matches_only=False, with_seq=True)
            read_bcalls = {p:None for p in ex20_pos}
            for pos in pair:
                if pos[0] != None and pos[1] != None: # ignore insertions & deletions
                    mcoord = pos[0]
                    ref_coord = pos[1] + 1
                    ref_base = pos[2].upper()
                    read_base = seq[mcoord]
                    # record read basecalls at each VCF position
                    if ref_coord in read_bcalls.keys():
                        read_bcalls[ref_coord] = read_base
            # Assign phase based on basecall combinations
            HG_MAT = True
            GM_MAT = True
            for p,bcall in bottom_HG_mat_calls_20.items():
                if bcall == 'G':
                    valid_bases = ['G','A']
                else:
                    valid_bases = [bcall]
                if read_bcalls[p] not in valid_bases:
                    HG_MAT = False
                    break
            for p,bcall in bottom_GM_mat_calls_20.items():
                if bcall == 'G':
                    valid_bases = ['G','A']
                else:
                    valid_bases = [bcall]
                if read_bcalls[p] not in valid_bases:
                    GM_MAT = False
                    break
            if [HG_MAT, GM_MAT].count(True) != 1:
                ex20_bottom_HP.append([read.qname,'Unphased'])
            elif GM_MAT == True:
                ex20_bottom_HP.append([read.qname,'GM12878_Maternal'])
            elif HG_MAT == True:
                ex20_bottom_HP.append([read.qname,'HG002_Maternal'])
py_ex20_bottom_cons_bam.close()


ex20_top_df = pd.DataFrame(ex20_top_HP, columns = ['ZMW','Haplotype'])
ex20_top_df['Haplotype'].value_counts()
ex20_bottom_df = pd.DataFrame(ex20_bottom_HP, columns = ['ZMW','Haplotype'])
ex20_bottom_df['Haplotype'].value_counts()

ex9_top_df['Region'] = 'Ex9'
ex9_bottom_df['Region'] = 'Ex9'
ex20_top_df['Region'] = 'Ex20'
ex20_bottom_df['Region'] = 'Ex20'
ex9_top_df['Strand'] = 'Top'
ex9_bottom_df['Strand'] = 'Bottom'
ex20_top_df['Strand'] = 'Top'
ex20_bottom_df['Strand'] = 'Bottom'

merged_HP_df = pd.concat([ex9_top_df, ex9_bottom_df, ex20_top_df, ex20_bottom_df])

merged_HP_df.to_csv('phasing_calls_consensus_Min3Dup_10K.csv', index=False)

