import pandas as pd
import numpy as np
import csv


# Using raw counts from the applicable strand for candidate variant counts (Ex. raw G & T counts from top strand at G/T base, not merge of G+A)

min_counts = 3
SNP_cutoff = 0.33

basecalls = pd.read_csv('patient_PIK3CA_top2_basecalls_minDup-3.tsv', sep='\t')
basecalls['exon'] = 'UNK'
basecalls.loc[(basecalls['position'] >= 179214924) & (basecalls['position'] <= 179218918), 'exon'] = 'Ex9'
basecalls.loc[(basecalls['position'] >= 179229955) & (basecalls['position'] <= 179234791), 'exon'] = 'Ex20'
basecalls = basecalls[(basecalls['obs1_raw'] + basecalls['obs2_raw']) > 0]

# Find top candidate variants for each sample ---------------------
all_vars_dfs = []
filt_var_dfs = []
samp_names = []
for df in basecalls.groupby('Sample'):
    new = df[1][['exon','position','ref_base','valid_strands','FIRST_raw', 'SECOND_raw', 'obs1_raw', 'obs2_raw']]
    # Reset valid strands based on top2 calls
    new_valid_strands = []
    for i in range(len(df[1])):
        var_key = ''.join(sorted([df[1].iloc[i]['FIRST_raw'], df[1].iloc[i]['SECOND_raw']]))
        if var_key == 'CG':
            new_valid_strands.append('neither')
        elif 'CT' == var_key:
            new_valid_strands.append('bottom')
        elif 'AG' == var_key:
            new_valid_strands.append('top')
        elif df[1].iloc[i]['SECOND_raw'] == 'C': # take only bottom strand
            new_valid_strands.append('bottom')
        elif df[1].iloc[i]['SECOND_raw'] == 'G': # take only top strand
            new_valid_strands.append('top')
        else:
            new_valid_strands.append('both')
    new['valid_strands'] = new_valid_strands
    top_sum = df[1][['top_A','top_C','top_G','top_T']].sum(axis=1)
    bottom_sum = df[1][['bottom_A','bottom_C','bottom_G','bottom_T']].sum(axis=1)
    new.loc[new['valid_strands'] == 'both','vaf'] = new.loc[new['valid_strands'] == 'both','obs2_raw'] / (top_sum + bottom_sum) # all counts, not only top 2 calls
    new.loc[new['valid_strands'] == 'top','vaf'] = new.loc[new['valid_strands'] == 'top','obs2_raw'] / top_sum # all counts, not only top 2 calls
    new.loc[new['valid_strands'] == 'bottom','vaf'] = new.loc[new['valid_strands'] == 'bottom','obs2_raw'] / bottom_sum # all counts, not only top 2 calls
    new.loc[new['valid_strands'] == 'neither','vaf'] = 0 # all counts, not only top 2 calls
    new['vaf_obs1-2'] = new['obs2_raw'] / (new['obs1_raw'] + new['obs2_raw'])
    new['homo_polymer'] = np.where((df[1]['Homopolymer_FIRST'] == True) | (df[1]['Homopolymer_SECOND'] == True), True, False)
    new['SNP'] = np.where(new['vaf'] > SNP_cutoff, True, False)
    new.sort_values(by='vaf', ascending=False, inplace=True)
    all_vars_dfs.append(new)
    samp_names.append(df[0])


SNPs = []
all_calls = []
top_calls = []
for df in basecalls.groupby('Sample'):
    new = df[1][['exon','position','ref_base','valid_strands','FIRST_raw', 'SECOND_raw', 'obs1_raw', 'obs2_raw','Homopolymer_FIRST','Homopolymer_SECOND']]
    # Using top2 VAF for SNP calls
    new['vaf'] = new['obs2_raw'] / (new['obs1_raw'] + new['obs2_raw'])
    new['homo_polymer'] = np.where((df[1]['Homopolymer_FIRST'] == True) | (df[1]['Homopolymer_SECOND'] == True), True, False)
    new['SNP'] = np.where(new['vaf'] > SNP_cutoff, True, False)
    filt = new[(new['obs2_raw'] >= min_counts) & (new['SNP'] == False)]
    filt.sort_values(by='vaf', ascending=False, inplace=True)
    filt['Sample'] = df[0]
    if len(filt) > 0:
        all_calls.append(filt)
    # WITH HP
    filt = new[(new['obs2_raw'] >= min_counts) & (new['SNP'] == False) & (new['homo_polymer'] == True)]
    filt.sort_values(by='vaf', ascending=False, inplace=True)
    filt['Sample'] = df[0]
    if len(filt) > 0:
        top_calls.append(filt.iloc[0])
    # NO HP    
    filt = new[(new['obs2_raw'] >= min_counts) & (new['SNP'] == False) & (new['homo_polymer'] == False)]
    filt.sort_values(by='vaf', ascending=False, inplace=True)
    filt['Sample'] = df[0]
    if len(filt) > 0:
        top_calls.append(filt.iloc[0])
    # Track SNPs
    snps = new[new['SNP'] == True]
    snps['Sample'] = df[0]
    if len(snps) > 0:
        SNPs.append(snps)

all_calls_merged = pd.concat(all_calls)
top_calls_merged = pd.concat(top_calls, axis=1).T


# Add coding region info
cds = pd.read_csv('PIK3CA_Gencode_v45_CDS.bed', sep="\t", names=['chrom','start','end'])

coding = []
for pos in top_calls_merged['position']:
    mask = (cds['start'] <= pos) & (pos <= cds['end'])
    if mask.any():
        coding.append(True)
    else:
        coding.append(False)
top_calls_merged['CDS'] = coding

coding = []
for pos in all_calls_merged['position']:
    mask = (cds['start'] <= pos) & (pos <= cds['end'])
    if mask.any():
        coding.append(True)
    else:
        coding.append(False)
all_calls_merged['CDS'] = coding

# In ClinVar database as P/LP?
clinVar_list = []
with open('PIK3CA_regions_clinVar.vcf') as vcf:
    reader = csv.reader(vcf, delimiter="\t")
    for line in reader:
        if not line[0].startswith('#'):
            var = [int(line[1]), line[3], line[4], int(line[2])]
            info = line[7].split(';')
            for field in info:
                sig = 'NONE'
                if field.startswith('CLNSIG='):
                    sig = field.replace('CLNSIG=','')
                    var.append(sig)
            clinVar_list.append(var)

clinVar_df = pd.DataFrame(clinVar_list, columns=['POS','REF','ALT','ID','CLNSIG'])

clnsig_list = []
for i in range(len(all_calls_merged)):
    row = all_calls_merged.iloc[i]
    match = clinVar_df[(clinVar_df['POS'] == row['position']) & (clinVar_df['REF'] == row['ref_base']) & (clinVar_df['ALT'] == row['SECOND_raw'])]
    if len(match) > 0:
        clnsig_list.append(match['CLNSIG'].values[0])
    else:
        clnsig_list.append('NA')
all_calls_merged["ClinVar"] = clnsig_list


# Final variant counts
all_calls_merged.to_csv('all_patient_calls.csv', index=False)

# Output patient SNPs
snp_df = pd.concat(SNPs)
snp_df.to_csv('patient_SNPs.csv', index=False)
