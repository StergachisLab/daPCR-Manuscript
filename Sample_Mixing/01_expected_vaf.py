import pandas as pd
import numpy as np
import pysam
import re
import subprocess


regions_bed = 'PIK3CA_regions.bed'

# HG002 VCF
hg_vcf = 'analysis-HG002_WGS-4142-deepvariant.phased.vcf.gz'
hg_filt_vcf = 'HG002_PIK3CA_regions.vcf'
command = f'bedtools intersect -a {hg_vcf} -b {regions_bed} > {hg_filt_vcf}'
output = subprocess.run(command, shell=True, check=True, capture_output=True, text=True)

# GM12878 VCF
gm_vcf = '/mmfs1/gscratch/stergachislab/mvollger/projects/k-mer-variant-phasing/results/GM12878/GM12878.haplotagged.vcf.gz'
gm_filt_vcf = 'GM12878_PIK3CA_regions.vcf'
command = f'bedtools intersect -a {gm_vcf} -b {regions_bed} > {gm_filt_vcf}'
output = subprocess.run(command, shell=True, check=True, capture_output=True, text=True)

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

variants = mdf.to_dict(orient='records')

# Exon 9 vs 20 based on BED regions
for v in variants:
    if v['POS'] > 179214924 and v['POS'] <= 179218918:
        v['REGION'] = 'Ex9'
    elif v['POS'] > 179229955 and v['POS'] <= 179234791:
        v['REGION'] = 'Ex20'
    else:
        v['REGION'] = 'Off-Target'

# calculate expected allele frequencies given mixing ratio
def expected_freq(d, mix):
    props = {d['REF']:0, d['ALT']:0}
    props[d['HG_PAT']] += (1/mix)/2
    props[d['HG_MAT']] += (1/mix)/2
    props[d['GM_PAT']] += (1-(1/mix))/2
    props[d['GM_MAT']] += (1-(1/mix))/2
    return(props)

mixes = [2,10,100,1000,10000]
new_var = []
for m in mixes:
    for v in variants:
        nv = v.copy()
        props = expected_freq(nv, m)
        nv['REF_EXP'] = props[nv['REF']]
        nv['ALT_EXP'] = props[nv['ALT']]
        nv['MIX'] = m
        new_var.append(nv)

var_df = pd.DataFrame(new_var)


# identify positions within homopolymer stretches --------------------------------------------------
polymer_len = 4

# replace a base in a seq to include possible seqs of ref and alt alleles
def replace_base(seq, index, new_base):
    if index < 0 or index >= len(seq):
        return(False)
    return(seq[:index] + new_base + seq[index+1:])

ref_fasta = "hg38.fa"
py_fasta = pysam.FastaFile(ref_fasta)

var_df['Homopolymer_REF'] = False
var_df['Homopolymer_ALT'] = False
for row in var_df.iterrows():
    pos = row[1]['POS']
    ref = row[1]['REF']
    alt = row[1]['ALT']
    # Subtracting 1 from polymer length to filter for homopolymer that overlaps the position
    seq = py_fasta.fetch('chr3', pos-polymer_len, pos+polymer_len-1) # 0-based, half-open
    ref_seq = replace_base(seq, polymer_len-1, ref)
    alt_seq = replace_base(seq, polymer_len-1, alt)
    homop_ref = [match.start() for match in re.finditer(ref*polymer_len, ref_seq)]
    homop_alt = [match.start() for match in re.finditer(alt*polymer_len, alt_seq)]
    if len(homop_ref) > 0:
        var_df.loc[row[0], 'Homopolymer_REF'] = True
    if len(homop_alt) > 0:
        var_df.loc[row[0], 'Homopolymer_ALT'] = True

var_df.to_csv('expected_VAF.tsv', sep="\t", index=False)

