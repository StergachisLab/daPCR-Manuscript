""" Identify sub-clusters of duplicates within large duplicate group(s) to track PCR errors accross PCR cycles. """

import pysam
import pandas as pd


phylo_nDups = 3
min_counts = 3
max_nMut = 10


# 1) Identify PCR errors -----------------------------------------------
counts_df_consensus_Humanized = pd.read_csv('htt_repeat_counts_Consensus_Humanized.tsv', sep='\t')
dev_df_humanized = pd.read_csv('group_bp_deviations_humanized.tsv', sep='\t')

sample_names = sorted(counts_df_consensus_Humanized['sample'].unique())
strands = ['top','bottom']

phylo_groups = counts_df_consensus_Humanized[counts_df_consensus_Humanized['nDups'] >= phylo_nDups]

# Create read dict of phylo read groups
phylo_seq_groups = dict()
raw_read_seqs = dict()
for i in range(len(phylo_groups)):
    group_zmw_consensus = phylo_groups.iloc[i]['zmw']
    group_raw_zmw = dev_df_humanized[dev_df_humanized['consensus_name'] == group_zmw_consensus]['raw_zmw'].to_list()
    phylo_seq_groups[group_zmw_consensus] = {'raw_reads':group_raw_zmw, 'basecalls':{}}
    for raw_zmw in group_raw_zmw:
        raw_read_seqs[raw_zmw] = dict() # dict of per-read non-ref basecalls

# Identify RAW Read per-read non-ref basecalls from each sample and strand
for strand in strands:
    for sname in sample_names:
        raw_bam = f'data/{sname}/{sname}_daPCR.mm10.q111.fa_aligned_{strand.upper()}.bam'
        if len(phylo_groups[(phylo_groups['strand'] == strand) & (phylo_groups['sample'] == sname)]) > 0:
            py_aln = pysam.AlignmentFile(raw_bam, "rb")
            for read in py_aln.fetch('htt.exp', 500, 3831):
                if read.qname in raw_read_seqs.keys():
                    seq = read.seq
                    pair = read.get_aligned_pairs(matches_only=True, with_seq=True)
                    for pos in pair:
                        mcoord = pos[0]
                        ref_coord = pos[1] + 1
                        ref_base = pos[2].upper()
                        if seq[mcoord] != ref_base:
                            raw_read_seqs[read.qname][ref_coord] = seq[mcoord]
            py_aln.close()

# Identify CONSENSUS Read per-read non-ref basecalls from each sample and strand (to filter raw read calls against)
for strand in strands:
    for sname in sample_names:
        consensus_bam = f'data/{sname}/{sname}_pbdup_{strand.upper()}.consensus_aligned.bam'
        if len(phylo_groups[(phylo_groups['strand'] == strand) & (phylo_groups['sample'] == sname)]) > 0:
            py_aln = pysam.AlignmentFile(consensus_bam, "rb")
            for read in py_aln.fetch('htt.exp', 500, 3831):
                if read.qname in phylo_seq_groups.keys():
                    seq = read.seq
                    pair = read.get_aligned_pairs(matches_only=True, with_seq=True)
                    for pos in pair:
                        mcoord = pos[0]
                        ref_coord = pos[1] + 1
                        ref_base = pos[2].upper()
                        if seq[mcoord] != ref_base:
                            phylo_seq_groups[read.qname]['basecalls'][ref_coord] = seq[mcoord]
            py_aln.close()


# Create DF of non-consensus-read basecalls (can't be at same position as likely deamination) by raw reads per group ----------------------------------------------
df_list = []
for cons_zmw,v in phylo_seq_groups.items():
    group_consensus_basecalls = v['basecalls']
    raw_group_zmws = v['raw_reads']
    # Count PCR errors to enable filtering
    group_counts = dict()
    for raw_z in raw_group_zmws:
        for var_pos,var_base in raw_read_seqs[raw_z].items():
            if var_pos not in group_consensus_basecalls.keys():
                var_code = f'{var_pos}:{var_base}'
                if var_code not in group_counts.keys():
                    group_counts[var_code] = 1
                else:
                    group_counts[var_code] += 1
    filtered_var_pos = dict()
    for gc_var,gc_num in group_counts.items():
        gc_pos,gc_base = gc_var.split(':')
        gc_pos = int(gc_pos)
        if gc_num >= min_counts:
            filtered_var_pos[gc_pos] = gc_base
    # zmw by base vars
    df_rows = []
    df_cols = sorted(filtered_var_pos.keys())
    for read in raw_group_zmws:
        read_calls = [0 for p in df_cols]
        for i in range(len(df_cols)):
            if int(df_cols[i]) in raw_read_seqs[read]:
                read_calls[i] = 1
            df_rows.append([cons_zmw, read, df_cols[i], read_calls[i]])
    # Convert DF to long
    df = pd.DataFrame(df_rows, columns=['consensus_read','raw_zmw','position','mutation'])
    df_list.append(df)

joint_df = pd.concat(df_list, ignore_index=True)


# dups and errors per group
mut_dup_df = pd.DataFrame(joint_df['consensus_read'].value_counts())
mut_dup_df = mut_dup_df.reset_index()

nDup_rep_lookup = phylo_groups.set_index('zmw')['nDups'].to_dict()
sample_rep_lookup = phylo_groups.set_index('zmw')['sample'].to_dict()
strand_rep_lookup = phylo_groups.set_index('zmw')['strand'].to_dict()

mut_dup_df['nDups'] = mut_dup_df['consensus_read'].map(nDup_rep_lookup)
mut_dup_df['nMut'] = mut_dup_df['count'] / mut_dup_df['nDups']
mut_dup_df['sample'] = mut_dup_df['consensus_read'].map(sample_rep_lookup)
mut_dup_df['strand'] = mut_dup_df['consensus_read'].map(strand_rep_lookup)


# nMut as a pbmarkdup QC filter ----------------------

# How many reads have > N mutations ????
z_nOnes = pd.DataFrame(joint_df[joint_df['mutation'] == 1].groupby('raw_zmw')['mutation'].value_counts())
z_nOnes = z_nOnes.reset_index().sort_values('count', ascending=False)[['raw_zmw','count']]
z_nOnes['consensus_read'] = z_nOnes['raw_zmw'].map(joint_df.set_index('raw_zmw')['consensus_read'].to_dict())

# For each group, how many read > cutoff --> Allowing 3 PCR errors per read
per_read_nMut = 3
nReads_above_nMut = z_nOnes[z_nOnes['count'] > per_read_nMut]['consensus_read'].value_counts().reset_index()
mut_dup_df['nReads_above_pr_nMut'] = mut_dup_df['consensus_read'].map(nReads_above_nMut.set_index('consensus_read')['count'].to_dict())
mut_dup_df['nReads_above_pr_nMut'] = mut_dup_df['nReads_above_pr_nMut'].fillna(0)
mut_dup_df['prop_reads_above_pr_nMut'] = mut_dup_df['nReads_above_pr_nMut'] / mut_dup_df['nDups']

cons_to_filter = mut_dup_df[mut_dup_df['nReads_above_pr_nMut'] > 0]['consensus_read'].unique().tolist()

# Filter dup groups ---------------------------------------------
joint_df_filtered = joint_df[~joint_df['consensus_read'].isin(cons_to_filter)]

# Output consensus ZMWs to filter out
with open('duplicate_groups_to_filter.txt','w') as fw:
    for c in cons_to_filter:
        fw.write(f'{c}\n')
