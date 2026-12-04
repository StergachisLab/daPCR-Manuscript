import pandas as pd
import numpy as np
import pysam


snps = pd.read_csv('patient_SNPs.csv')

snps = snps[(~snps['FIRST_raw'].isin(['G','C'])) & (~snps['SECOND_raw'].isin(['G','C'])) & (snps['position'] != 179230597)] # 179230597 is homopolymer for both alleles


# Update strand classifications based on SNP calls
strand_calls = []
for i in range(len(snps)):
    row = snps.iloc[i,]
    top2_s = ''.join(sorted(row[['FIRST_raw','SECOND_raw']].values))
    if top2_s == 'AG':
        strand = 'top'
    elif top2_s == 'CT':
        strand = 'bottom'
    else:
        strand = 'both'
    strand_calls.append(strand)
snps['strand2'] = strand_calls

regions = {'Ex9':{'start':179214924, 'end':179218918}, 'Ex20':{'start':179229955, 'end':179234791}}

# Phase Consensus Reads --------------------------------------------------

min_dups = 3
samp_haps = []
hap_value_counts = []

for samp in sorted(snps['Sample'].unique()):
    top_bam = f'data/{samp}/{samp}_pbdup_TOP.consensus_aligned.bam'
    bot_bam = f'data/{samp}/{samp}_pbdup_BOTTOM.consensus_aligned.bam'
    # EXON 9 -------------------------------------------------------------------
    exon9_combos = []
    top_vars = snps[(snps['Sample'] == samp) & (snps['exon'] == 'Ex9') & (snps['strand2'] == 'both')]
    py_top_cons_bam = pysam.AlignmentFile(top_bam, "rb")
    for read in py_top_cons_bam.fetch('chr3',179214924,179218918):
        if read.is_secondary == False and read.is_supplementary == False:
            dup_count = read.get_tag('dc')
            if dup_count >= min_dups:
                seq = read.seq
                pair = read.get_aligned_pairs(matches_only=False, with_seq=True)
                read_bcalls = {p:'N' for p in top_vars['position']}
                for pos in pair:
                    if pos[0] != None and pos[1] != None: # ignore insertions & deletions
                        mcoord = pos[0]
                        ref_coord = pos[1] + 1
                        ref_base = pos[2].upper()
                        read_base = seq[mcoord]
                        if ref_coord in read_bcalls.keys():
                            read_bcalls[ref_coord] = read_base
                read_basecall_combo = [read_bcalls[bc] for bc in sorted(top_vars['position'])]
                exon9_combos.append(read_basecall_combo)
    var_pos = [p for p in top_vars['position']]
    df = pd.DataFrame(exon9_combos, columns=var_pos)
    df['concat'] = df.iloc[:,0:len(df.columns)].fillna('').agg(''.join, axis=1)
    counts = df.value_counts('concat')
    i = 1
    for combo,n in counts.items():
        if i < 3:
            for p in range(len(var_pos)):
                samp_haps.append([samp,'top',9,df.columns[p],combo[p],f'H{i}'])
        else:
            break
        i += 1
        hap_value_counts.append([combo, n, samp, 'top','Ex9'])
    exon9_combos = []
    bottom_vars = snps[(snps['Sample'] == samp) & (snps['exon'] == 'Ex9') & (snps['strand2'] == 'both')]
    py_bottom_cons_bam = pysam.AlignmentFile(bot_bam, "rb")
    for read in py_bottom_cons_bam.fetch('chr3',179214924,179218918):
        if read.is_secondary == False and read.is_supplementary == False:
            dup_count = read.get_tag('dc')
            if dup_count >= min_dups:
                seq = read.seq
                pair = read.get_aligned_pairs(matches_only=False, with_seq=True)
                read_bcalls = {p:'N' for p in bottom_vars['position']}
                for pos in pair:
                    if pos[0] != None and pos[1] != None: # ignore insertions & deletions
                        mcoord = pos[0]
                        ref_coord = pos[1] + 1
                        ref_base = pos[2].upper()
                        read_base = seq[mcoord]
                        if ref_coord in read_bcalls.keys():
                            read_bcalls[ref_coord] = read_base
                read_basecall_combo = [read_bcalls[bc] for bc in sorted(bottom_vars['position'])]
                exon9_combos.append(read_basecall_combo)
    var_pos = [p for p in bottom_vars['position']]
    df = pd.DataFrame(exon9_combos, columns=var_pos)
    df['concat'] = df.iloc[:,0:len(df.columns)].fillna('').agg(''.join, axis=1)
    counts = df.value_counts('concat')
    i = 1
    for combo,n in counts.items():
        if i < 3:
            for p in range(len(var_pos)):
                samp_haps.append([samp,'bottom',9,df.columns[p],combo[p],f'H{i}'])
        else:
            break
        i += 1
        hap_value_counts.append([combo, n, samp, 'bottom','Ex9'])
    # EXON 20 -------------------------------------------------------------------
    exon20_combos = []
    top_vars = snps[(snps['Sample'] == samp) & (snps['exon'] == 'Ex9') & (snps['strand2'] == 'both')]
    for read in py_top_cons_bam.fetch('chr3',179229955,179234791):
        if read.is_secondary == False and read.is_supplementary == False:
            dup_count = read.get_tag('dc')
            if dup_count >= min_dups:
                seq = read.seq
                pair = read.get_aligned_pairs(matches_only=False, with_seq=True)
                read_bcalls = {p:'N' for p in top_vars['position']}
                for pos in pair:
                    if pos[0] != None and pos[1] != None: # ignore insertions & deletions
                        mcoord = pos[0]
                        ref_coord = pos[1] + 1
                        ref_base = pos[2].upper()
                        read_base = seq[mcoord]
                        if ref_coord in read_bcalls.keys():
                            read_bcalls[ref_coord] = read_base
                read_basecall_combo = [read_bcalls[bc] for bc in sorted(top_vars['position'])]
                exon20_combos.append(read_basecall_combo)
    var_pos = [p for p in top_vars['position']]
    df = pd.DataFrame(exon20_combos, columns=var_pos)
    df['concat'] = df.iloc[:,0:len(df.columns)].fillna('').agg(''.join, axis=1)
    counts = df.value_counts('concat')
    i = 1
    for combo,n in counts.items():
        if i < 3:
            for p in range(len(var_pos)):
                samp_haps.append([samp,'top',20,df.columns[p],combo[p],f'H{i}'])
        else:
            break
        i += 1
        hap_value_counts.append([combo, n, samp, 'top','Ex20'])
    py_top_cons_bam.close()
    exon20_combos = []
    bottom_vars = snps[(snps['Sample'] == samp) & (snps['exon'] == 'Ex9') & (snps['strand2'] == 'both')]
    for read in py_bottom_cons_bam.fetch('chr3',179229955,179234791):
        if read.is_secondary == False and read.is_supplementary == False:
            dup_count = read.get_tag('dc')
            if dup_count >= min_dups:
                seq = read.seq
                pair = read.get_aligned_pairs(matches_only=False, with_seq=True)
                read_bcalls = {p:'N' for p in bottom_vars['position']}
                for pos in pair:
                    if pos[0] != None and pos[1] != None: # ignore insertions & deletions
                        mcoord = pos[0]
                        ref_coord = pos[1] + 1
                        ref_base = pos[2].upper()
                        read_base = seq[mcoord]
                        if ref_coord in read_bcalls.keys():
                            read_bcalls[ref_coord] = read_base
                read_basecall_combo = [read_bcalls[bc] for bc in sorted(bottom_vars['position'])]
                exon20_combos.append(read_basecall_combo)
    var_pos = [p for p in bottom_vars['position']]
    df = pd.DataFrame(exon20_combos, columns=var_pos)
    df['concat'] = df.iloc[:,0:len(df.columns)].fillna('').agg(''.join, axis=1)
    counts = df.value_counts('concat')
    i = 1
    for combo,n in counts.items():
        if i < 3:
            for p in range(len(var_pos)):
                samp_haps.append([samp,'bottom',20,df.columns[p],combo[p],f'H{i}'])
        else:
            break
        i += 1
        hap_value_counts.append([combo, n, samp, 'bottom','Ex20'])
    py_bottom_cons_bam.close()

hap_value_counts_df = pd.DataFrame(hap_value_counts, columns=['seq','count','sample','strand','exon'])

hap_df = pd.DataFrame(samp_haps, columns=['sample','strand','exon','position','base','hap'])
hap_df = hap_df[hap_df['base'] != 'N']

# Manually assign parental haplotypes for accurate per-read phasing
hap_df.loc[hap_df['base'] == 'A','hap'] = 'H1'
hap_df.loc[hap_df['base'] == 'T','hap'] = 'H2'
hap_df.loc[hap_df['hap_str'] == 'PS01342_5_v2108023-179217522-A','hap'] = 'H1'
hap_df.loc[hap_df['hap_str'] == 'PS01342_5_v2108023-179217522-T','hap'] = 'H2'
hap_df.loc[hap_df['hap_str'] == 'PS01345_8_v2206008-P-179234719-G','hap'] = 'H1'
hap_df.loc[hap_df['hap_str'] == 'PS01345_8_v2206008-P-179234719-T','hap'] = 'H2'

# Write Hap calls
hap_df.to_csv('patient_haplotype_SNP_assignments.tsv', sep="\t", index=False)


# Read in putative variants and get phased counts
all_calls_merged = pd.read_csv('all_patient_calls.csv')

# Add placeholder values for Hap Counts
all_calls_merged['obs1_H1'] = 0
all_calls_merged['obs1_H2'] = 0
all_calls_merged['obs2_H1'] = 0
all_calls_merged['obs2_H2'] = 0

# Variant counts by haplotype ----------------------------------------------
hap_call_cutoff = 0.8
for samp in sorted(snps['Sample'].unique()):
    top_bam = f'data/{samp}/{samp}_pbdup_TOP.consensus_aligned.bam'
    bot_bam = f'data/{samp}/{samp}_pbdup_BOTTOM.consensus_aligned.bam'
    py_top_cons_bam = pysam.AlignmentFile(top_bam, "rb")
    py_bottom_cons_bam = pysam.AlignmentFile(bot_bam, "rb")
    for k,v in regions.items():
        hap_pos = hap_df[(hap_df['sample'] == samp) & (hap_df['exon'] == int(k.replace('Ex',''))) & (hap_df['strand'] == 'top')]
        check_vars = all_calls_merged[(all_calls_merged['Sample'] == samp) & (all_calls_merged['exon'] == k)]
        H1_lookup = hap_pos[hap_pos['hap'] == 'H1'].set_index('position')['base'].to_dict()
        H2_lookup = hap_pos[hap_pos['hap'] == 'H2'].set_index('position')['base'].to_dict()
        H1_counts = {p:{} for p in check_vars['position']}
        H2_counts = {p:{} for p in check_vars['position']}
        # Ensure there are variants to phase and count in the target region
        if len(hap_pos) > 0 and len(check_vars) > 0:
            for i in range(len(check_vars)):
                row = check_vars.iloc[i]
                H1_counts[row['position']] = {row['FIRST_raw']:0, row['SECOND_raw']:0}
                H2_counts[row['position']] = {row['FIRST_raw']:0, row['SECOND_raw']:0} 
            for read in py_top_cons_bam.fetch('chr3', v['start'], v['end']):
                if read.is_secondary == False and read.is_supplementary == False:
                    dup_count = read.get_tag('dc')
                    if dup_count >= min_dups:
                        seq = read.seq
                        pair = read.get_aligned_pairs(matches_only=False, with_seq=True)
                        read_bcalls = {p:'N' for p in hap_pos['position']}
                        var_basecalls = {p:'N' for p in check_vars['position']}
                        for pos in pair:
                            if pos[0] != None and pos[1] != None: # ignore insertions & deletions
                                mcoord = pos[0]
                                ref_coord = pos[1] + 1
                                ref_base = pos[2].upper()
                                read_base = seq[mcoord]
                                if ref_coord in read_bcalls.keys():
                                    read_bcalls[ref_coord] = read_base
                                if ref_coord in var_basecalls.keys():
                                    var_basecalls[ref_coord] = read_base
                        # match basecalls against haplotypes
                        h1 = 0
                        h1_non = 0
                        h2 = 0
                        h2_non = 0
                        for p in read_bcalls.keys():
                            if read_bcalls[p] == H1_lookup[p]:
                                h1 += 1
                            else:
                                h1_non += 1
                            if read_bcalls[p] == H2_lookup[p]:
                                h2 += 1
                            else:
                                h2_non += 1
                        if h1/(h1+h1_non) >= hap_call_cutoff:
                            hap = 'H1'
                        elif h2/(h2+h2_non) >= hap_call_cutoff:
                            hap = 'H2'
                        else:
                            hap = 'UNK'
                        # Update hap var counts
                        if hap == 'H1':
                            for k,v in var_basecalls.items():
                                if v in H1_counts[k].keys():
                                    H1_counts[k][v] += 1
                        elif hap == 'H2':
                            for k,v in var_basecalls.items():
                                if v in H2_counts[k].keys():
                                    H2_counts[k][v] += 1
            # Update sample hap counts
            for i in range(len(check_vars)):
                p = check_vars.iloc[i]['position']
                b1 = check_vars.iloc[i]['FIRST_raw']
                b2 = check_vars.iloc[i]['SECOND_raw']
                # Only consider counts from toip/bottom when B/C base is involved
                if b1 != 'C' and b2 != 'C':
                    all_calls_merged.loc[(all_calls_merged['Sample'] == samp) & (all_calls_merged['position'] == p),'obs1_H1'] += H1_counts[p][b1]
                    all_calls_merged.loc[(all_calls_merged['Sample'] == samp) & (all_calls_merged['position'] == p),'obs1_H2'] += H2_counts[p][b1]
                    all_calls_merged.loc[(all_calls_merged['Sample'] == samp) & (all_calls_merged['position'] == p),'obs2_H1'] += H1_counts[p][b2]
                    all_calls_merged.loc[(all_calls_merged['Sample'] == samp) & (all_calls_merged['position'] == p),'obs2_H2'] += H2_counts[p][b2]
    py_top_cons_bam.close()
    # BOTTOM read file
    for k,v in regions.items():
        hap_pos = hap_df[(hap_df['sample'] == samp) & (hap_df['exon'] == int(k.replace('Ex',''))) & (hap_df['strand'] == 'bottom')]
        check_vars = all_calls_merged[(all_calls_merged['Sample'] == samp) & (all_calls_merged['exon'] == k)]
        H1_lookup = hap_pos[hap_pos['hap'] == 'H1'].set_index('position')['base'].to_dict()
        H2_lookup = hap_pos[hap_pos['hap'] == 'H2'].set_index('position')['base'].to_dict()
        H1_counts = {p:{} for p in check_vars['position']}
        H2_counts = {p:{} for p in check_vars['position']}
        # Ensure there are variants to phase and count in the target region
        if len(hap_pos) > 0 and len(check_vars) > 0:
            for i in range(len(check_vars)):
                row = check_vars.iloc[i]
                H1_counts[row['position']] = {row['FIRST_raw']:0, row['SECOND_raw']:0}
                H2_counts[row['position']] = {row['FIRST_raw']:0, row['SECOND_raw']:0} 
            for read in py_bottom_cons_bam.fetch('chr3', v['start'], v['end']):
                if read.is_secondary == False and read.is_supplementary == False:
                    dup_count = read.get_tag('dc')
                    if dup_count >= min_dups:
                        seq = read.seq
                        pair = read.get_aligned_pairs(matches_only=False, with_seq=True)
                        read_bcalls = {p:'N' for p in hap_pos['position']}
                        var_basecalls = {p:'N' for p in check_vars['position']}
                        for pos in pair:
                            if pos[0] != None and pos[1] != None: # ignore insertions & deletions
                                mcoord = pos[0]
                                ref_coord = pos[1] + 1
                                ref_base = pos[2].upper()
                                read_base = seq[mcoord]
                                if ref_coord in read_bcalls.keys():
                                    read_bcalls[ref_coord] = read_base
                                if ref_coord in var_basecalls.keys():
                                    var_basecalls[ref_coord] = read_base
                        # match basecalls against haplotypes
                        h1 = 0
                        h1_non = 0
                        h2 = 0
                        h2_non = 0
                        for p in read_bcalls.keys():
                            if read_bcalls[p] == H1_lookup[p]:
                                h1 += 1
                            else:
                                h1_non += 1
                            if read_bcalls[p] == H2_lookup[p]:
                                h2 += 1
                            else:
                                h2_non += 1
                        if h1/(h1+h1_non) >= hap_call_cutoff:
                            hap = 'H1'
                        elif h2/(h2+h2_non) >= hap_call_cutoff:
                            hap = 'H2'
                        else:
                            hap = 'UNK'
                        # Update hap var counts
                        if hap == 'H1':
                            for k,v in var_basecalls.items():
                                if v in H1_counts[k].keys():
                                    H1_counts[k][v] += 1
                        elif hap == 'H2':
                            for k,v in var_basecalls.items():
                                if v in H2_counts[k].keys():
                                    H2_counts[k][v] += 1
            # Update sample hap counts
            for i in range(len(check_vars)):
                p = check_vars.iloc[i]['position']
                b1 = check_vars.iloc[i]['FIRST_raw']
                b2 = check_vars.iloc[i]['SECOND_raw']
                # Only consider counts from toip/bottom when B/C base is involved
                if b1 != 'G' and b2 != 'G':
                    all_calls_merged.loc[(all_calls_merged['Sample'] == samp) & (all_calls_merged['position'] == p),'obs1_H1'] += H1_counts[p][b1]
                    all_calls_merged.loc[(all_calls_merged['Sample'] == samp) & (all_calls_merged['position'] == p),'obs1_H2'] += H2_counts[p][b1]
                    all_calls_merged.loc[(all_calls_merged['Sample'] == samp) & (all_calls_merged['position'] == p),'obs2_H1'] += H1_counts[p][b2]
                    all_calls_merged.loc[(all_calls_merged['Sample'] == samp) & (all_calls_merged['position'] == p),'obs2_H2'] += H2_counts[p][b2]
    py_bottom_cons_bam.close()

phased_counts = all_calls_merged[all_calls_merged['Sample'].isin(hap_df['sample'].unique())]
all_calls_merged['phased'] = np.where(all_calls_merged['Sample'].isin(hap_df['sample'].unique()), True, False)

phased_support = []
for i in range(len(all_calls_merged)):
    row = all_calls_merged.iloc[i]
    if row['phased'] == False:
        phased_support.append(False)
    else:
        if ((row['obs2_H1']/(row['obs2_H1']+row['obs2_H2'])) > 0.8 and row['obs2_H2'] < 3) or ((row['obs2_H2']/(row['obs2_H1']+row['obs2_H2'])) > 0.8 and row['obs2_H1'] < 3):
            phased_support.append(True)
        else:
            phased_support.append(False)

all_calls_merged['phased_support'] = phased_support
all_calls_merged.to_csv('all_patient_calls_with_phasing.csv', index=False)


# Check how many non-zero counts are outside of identified SNPs -------------------------------------

samp3_top2 = pd.read_csv('patient_PIK3CA_top2_basecalls_minDup-3.tsv', sep="\t")

samp3_top2_snp = []
for i in range(len(samp3_top2)):
    row = samp3_top2.iloc[i]
    snp_match = snps[(snps['Sample'] == row['Sample']) & (snps['position'] == row['position'])]
    if len(snp_match) > 0:
        samp3_top2_snp.append(True)
    else:
        samp3_top2_snp.append(False)

samp3_top2['SNP'] = samp3_top2_snp

t2_noHP = samp3_top2[(samp3_top2['Homopolymer_FIRST'] == False) & (samp3_top2['Homopolymer_SECOND'] == False) & (samp3_top2['SNP'] == False)]

c_cutoff = 0
result = t2_noHP.groupby("Sample")["obs2_raw"].apply(lambda x: pd.Series({"above": (x > c_cutoff).sum(),"below_or_equal": (x <= c_cutoff).sum()}))
print(result)


# Coding sequence only
cds = pd.read_csv('PIK3CA_Gencode_v45_CDS.bed', sep="\t", names=['chrom','start','end']) # Add coding region info
coding = []
for pos in samp3_top2['position']:
    mask = (cds['start'] <= pos) & (pos <= cds['end'])
    if mask.any():
        coding.append(True)
    else:
        coding.append(False)
samp3_top2['CDS'] = coding

t2_noHP_CDS = samp3_top2[(samp3_top2['Homopolymer_FIRST'] == False) & (samp3_top2['Homopolymer_SECOND'] == False) & (samp3_top2['SNP'] == False) & (samp3_top2['CDS'] == True)]

c_cutoff = 2
result = t2_noHP_CDS.groupby("Sample")["obs2_raw"].apply(lambda x: pd.Series({"above": (x > c_cutoff).sum(), "below_or_equal": (x <= c_cutoff).sum()}))
print(result)
