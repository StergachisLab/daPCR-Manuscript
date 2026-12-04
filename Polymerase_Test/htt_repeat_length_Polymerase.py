import pysam
import pandas as pd
from glob import glob


min_dist = 30
min_da = 8
padding = 10 # Padded interval

# Humanized
chrom = 'htt.exp'
rStart = 500
rEnd = 3831
# Actual repeat interval in ref coordinates
rep_start = 2170
rep_end = 2508

# Mouse mm10
chrom_mm10 = 'chr5'
rStart_mm10 = 34760400
rEnd_mm10 = 34763141
# Actual repeat interval in ref coordinates
rep_start_mm10 = 34761958
rep_end_mm10 = 34761978


sample_names = ['HTT_m12Liv_daPCR_RepliQa_bc2094', 'HTT_m12Liv_daPCR_Q5U_bc2095', 'HTT_m12Liv_daPCR_KOD_bc2096']


def count_da(read_obj, strand):
    # based on the proportion of C->T & G->A determine the strand acted upon by DddA
    # only counting single base substitutions
    seq = read_obj.query_sequence
    pair = read_obj.get_aligned_pairs(matches_only=False, with_seq=True)
    c = 0
    g = 0
    for pos in pair:
        if pos[0] == None or pos[1] == None: # indel, ignore
            pass
        else:
            qi = pos[0]
            ref_pos = pos[2].upper()
            if seq[qi] != ref_pos:
                change = ref_pos + seq[qi]
                if change == "CT":
                    c += 1
                elif change == 'GA':
                    g += 1
    if strand == 'top':
        return(c)
    elif strand == 'bottom':
        return(g)
    else:
        return(0)


# Consensus reads --------------------------------------------------------------------
cons_bams_top = []
for bam in sorted(glob('data/*/HTT_m12Liv_daPCR_*_pbdup_TOP.consensus_aligned.bam')):
    sname = bam.split('/')[1]
    if sname in sample_names:
        cons_bams_top.append(bam)
cons_bams_bottom = []
for bam in sorted(glob('data/*/HTT_m12Liv_daPCR_*_pbdup_BOTTOM.consensus_aligned.bam')):
    sname = bam.split('/')[1]
    if sname in sample_names:
        cons_bams_bottom.append(bam)


def count_repeats(bam, strand, chrom, rStart, rEnd, rep_start, rep_end):
    # Return CAG repeat info for humanized mouse striatum Htt
    min_dup = 3
    py_aln = pysam.AlignmentFile(bam, "rb")
    sample = bam.split('/')[1]
    rep_lengths = []
    for read in py_aln.fetch(chrom, rStart, rEnd):
        if read.has_tag('dc'):
            ndups = read.get_tag('dc')
            if read.is_secondary == False and read.is_supplementary == False and ndups >= min_dup:
                if abs(rStart - read.reference_start) <= min_dist*2 and abs(rEnd - read.reference_end) <= min_dist*2:
                    n_da = count_da(read, strand)
                    if n_da >= min_da:
                        seq = read.seq
                        pair = read.get_aligned_pairs(matches_only=False, with_seq=True)
                        # Find start & end molecular coordinates
                        rep_mol_start = 100000
                        rep_mol_end = 0
                        for pos in pair:
                            if (pos[0] != None) and (pos[1] != None):
                                mcoord = pos[0]
                                ref_coord = pos[1] + 1
                                if (ref_coord >= rep_start-padding) and (ref_coord <= rep_end+padding):
                                    if mcoord < rep_mol_start:
                                        rep_mol_start = mcoord
                                    if mcoord > rep_mol_end:
                                        rep_mol_end = mcoord
                        # Extract repeat region sequence
                        rep_seq = ''
                        for pos in pair:
                            if (pos[0] != None) and (pos[1] != None):
                                mcoord = pos[0]
                                ref_coord = pos[1] + 1
                                if (ref_coord >= rep_start-padding) and (ref_coord <= rep_end+padding):
                                    ref_base = pos[2].upper()
                                    read_base = seq[mcoord]
                                    rep_seq += read_base
                            elif (pos[0] != None) and (pos[1] == None):
                                mcoord = pos[0]
                                if (mcoord >= rep_mol_start) & (mcoord <= rep_mol_end):
                                    read_base = seq[mcoord]
                                    rep_seq += read_base
                        trimmed_seq = rep_seq[padding:-padding]
                        rep_lengths.append([sample, strand, read.qname, ndups, len(trimmed_seq), len(trimmed_seq)/3, trimmed_seq])
    py_aln.close()
    return(rep_lengths)

header = ['sample', 'strand', 'zmw', 'nDups', 'repeat_bp', 'repeat_number', 'repeat_seq']

out_rows = []
for i in range(len(cons_bams_top)):
    lt = count_repeats(cons_bams_top[i], 'top', chrom, rStart, rEnd, rep_start, rep_end)
    lb = count_repeats(cons_bams_bottom[i], 'bottom', chrom, rStart, rEnd, rep_start, rep_end)
    out_rows += lt
    out_rows += lb
counts_df_consensus_Humanized = pd.DataFrame(out_rows, columns = header)
counts_df_consensus_Humanized.to_csv('htt_repeat_counts_Consensus_Humanized.tsv', sep='\t', index = False)

out_rows_mm10 = []
for i in range(len(cons_bams_top)):
    lt = count_repeats(cons_bams_top[i], 'top', chrom_mm10, rStart_mm10, rEnd_mm10, rep_start_mm10, rep_end_mm10)
    lb = count_repeats(cons_bams_bottom[i], 'bottom', chrom_mm10, rStart_mm10, rEnd_mm10, rep_start_mm10, rep_end_mm10)
    out_rows_mm10 += lt
    out_rows_mm10 += lb
counts_df_consensus_mm10 = pd.DataFrame(out_rows_mm10, columns = header)
counts_df_consensus_mm10.to_csv('htt_repeat_counts_Consensus_mm10.tsv', sep='\t', index = False)


# Raw reads --------------------------------------------------------------------
raw_bams_top = []
for bam in sorted(glob('data/*/HTT_m12Liv_daPCR_*_daPCR.mm10.q111.fa_aligned_TOP.bam')):
    sname = bam.split('/')[1]
    if sname in sample_names:
        raw_bams_top.append(bam)
raw_bams_bottom = []
for bam in sorted(glob('data/*/HTT_m12Liv_daPCR_*_daPCR.mm10.q111.fa_aligned_BOTTOM.bam')):
    sname = bam.split('/')[1]
    if sname in sample_names:
        raw_bams_bottom.append(bam)

def count_repeats_Raw(bam, strand, chrom, rStart, rEnd, rep_start, rep_end):
    # Return CAG repeat info for humanized mouse striatum Htt
    py_aln = pysam.AlignmentFile(bam, "rb")
    sample = bam.split('/')[1]
    rep_lengths = []
    for read in py_aln.fetch(chrom, rStart, rEnd):
        if read.is_secondary == False and read.is_supplementary == False:
            if abs(rStart - read.reference_start) <= min_dist*2 and abs(rEnd - read.reference_end) <= min_dist*2:
                n_da = count_da(read, strand)
                if n_da >= min_da:
                    seq = read.seq
                    pair = read.get_aligned_pairs(matches_only=False, with_seq=True)
                    # Find start & end molecular coordinates
                    rep_mol_start = 100000
                    rep_mol_end = 0
                    for pos in pair:
                        if (pos[0] != None) and (pos[1] != None):
                            mcoord = pos[0]
                            ref_coord = pos[1] + 1
                            if (ref_coord >= rep_start-padding) and (ref_coord <= rep_end+padding):
                                if mcoord < rep_mol_start:
                                    rep_mol_start = mcoord
                                if mcoord > rep_mol_end:
                                    rep_mol_end = mcoord
                    # Extract repeat region seequence
                    rep_seq = ''
                    for pos in pair:
                        if (pos[0] != None) and (pos[1] != None):
                            mcoord = pos[0]
                            ref_coord = pos[1] + 1
                            if (ref_coord >= rep_start-padding) and (ref_coord <= rep_end+padding):
                                ref_base = pos[2].upper()
                                read_base = seq[mcoord]
                                rep_seq += read_base
                        elif (pos[0] != None) and (pos[1] == None):
                            mcoord = pos[0]
                            if (mcoord >= rep_mol_start) & (mcoord <= rep_mol_end):
                                read_base = seq[mcoord]
                                rep_seq += read_base
                    trimmed_seq = rep_seq[padding:-padding]
                    rep_lengths.append([sample, strand, read.qname, 'NA', len(trimmed_seq), len(trimmed_seq)/3, trimmed_seq])
    py_aln.close()
    return(rep_lengths)


out_rows_raw_humanized = []
for i in range(len(raw_bams_top)):
    lt = count_repeats_Raw(raw_bams_top[i], 'top', chrom, rStart, rEnd, rep_start, rep_end)
    lb = count_repeats_Raw(raw_bams_bottom[i], 'bottom', chrom, rStart, rEnd, rep_start, rep_end)
    out_rows_raw_humanized += lt
    out_rows_raw_humanized += lb
counts_df_raw_humanized = pd.DataFrame(out_rows_raw_humanized, columns = header)
counts_df_raw_humanized.to_csv('htt_repeat_counts_RawReads_Humanized.tsv', sep='\t', index = False)

out_rows_raw_mm10 = []
for i in range(len(raw_bams_top)):
    lt = count_repeats_Raw(raw_bams_top[i], 'top', chrom_mm10, rStart_mm10, rEnd_mm10, rep_start_mm10, rep_end_mm10)
    lb = count_repeats_Raw(raw_bams_bottom[i], 'bottom', chrom_mm10, rStart_mm10, rEnd_mm10, rep_start_mm10, rep_end_mm10)
    out_rows_raw_mm10 += lt
    out_rows_raw_mm10 += lb
counts_df_raw_mm10 = pd.DataFrame(out_rows_raw_mm10, columns = header)
counts_df_raw_mm10.to_csv('htt_repeat_counts_RawReads_mm10.tsv', sep='\t', index = False)


# Associate Consensus reads with their constitutive raw reads ---------------------------------------------

# set of valid ZMWs from above BAM loops
consensus_zmw = set(counts_df_consensus_Humanized['zmw'])
consensus_zmw_rawNames = {z.replace('/ccs_consensus','/ccs') for z in consensus_zmw}
consensus_dup_zmws_Humanized = {cons:set() for cons in consensus_zmw_rawNames}

consensus_zmw = set(counts_df_consensus_mm10['zmw'])
consensus_zmw_rawNames = {z.replace('/ccs_consensus','/ccs') for z in consensus_zmw}
consensus_dup_zmws_mm10 = {cons:set() for cons in consensus_zmw_rawNames}

for samp in sample_names:
    top_dup_fa = f'data/{samp}/{samp}_duplicates_TOP.fa'
    bottom_dup_fa = f'data/{samp}/{samp}_duplicates_BOTTOM.fa'
    with open(top_dup_fa) as fr:
        for line in fr:
            if line.startswith('>'):
                dupz,cons_z,ds = line.split(' ')
                dupz = dupz.lstrip('>')
                cons_z = cons_z.lstrip('du:Z:')
                if cons_z in consensus_dup_zmws_Humanized.keys():
                    consensus_dup_zmws_Humanized[cons_z].add(dupz)
                elif cons_z in consensus_dup_zmws_mm10.keys():
                    consensus_dup_zmws_mm10[cons_z].add(dupz)
    with open(bottom_dup_fa) as fr:
        for line in fr:
            if line.startswith('>'):
                dupz,cons_z,ds = line.split(' ')
                dupz = dupz.lstrip('>')
                cons_z = cons_z.lstrip('du:Z:')
                if cons_z in consensus_dup_zmws_Humanized.keys():
                    consensus_dup_zmws_Humanized[cons_z].add(dupz)
                elif cons_z in consensus_dup_zmws_mm10.keys():
                    consensus_dup_zmws_mm10[cons_z].add(dupz)


# Output list of repeat lengths and list of dup zmws for each consensus read -----------------------------------------------------------------
raw_rep_lookup = counts_df_raw_humanized.set_index('zmw')['repeat_bp'].to_dict()
cons_rep_lookup = counts_df_consensus_Humanized.set_index('zmw')['repeat_bp'].to_dict()
group_lengths_wide_df = counts_df_consensus_Humanized[['sample','strand','zmw', 'nDups', 'repeat_bp','repeat_number']]
group_lengths_wide_df['group_bp'] = None
group_lengths_wide_df['group_zmws'] = None

for k,v in consensus_dup_zmws_Humanized.items():
    group_zmws = [k] + list(v)
    group_bp = [str(raw_rep_lookup[z]) for z in group_zmws]
    group_lengths_wide_df.loc[group_lengths_wide_df['zmw'] == f'{k}_consensus', 'group_bp'] = ','.join(group_bp)
    group_lengths_wide_df.loc[group_lengths_wide_df['zmw'] == f'{k}_consensus', 'group_zmws'] = ','.join(group_zmws)
group_lengths_wide_df.to_csv('htt_group_repeat_lengths_Humanized.tsv', sep='\t', index = False)

# Output long df of per-dup length deviation from the consensus read
dev_rows = []
for k,v in consensus_dup_zmws_Humanized.items():
    con_name = k + '_consensus'
    con_bp = cons_rep_lookup[con_name]
    group_zmws = [k] + list(v)
    for i in range(len(group_zmws)):
        dz = group_zmws[i]
        dup_bp = raw_rep_lookup[dz]
        pdl = [con_name, con_bp, dz, dup_bp, dup_bp-con_bp]
        dev_rows.append(pdl)
dev_df_humanized = pd.DataFrame(dev_rows, columns = ['consensus_name','consensus_bp','raw_zmw','raw_bp','bp_deviation'])
mapping_dict = counts_df_consensus_Humanized.set_index('zmw')['sample'].to_dict()
dev_df_humanized['sample'] = dev_df_humanized['consensus_name'].map(mapping_dict)
dev_df_humanized['Mode_Value'] = dev_df_humanized.groupby('consensus_name')['raw_bp'].transform(lambda x: x.mode().iloc[0])

raw_rep_lookup = counts_df_raw_mm10.set_index('zmw')['repeat_bp'].to_dict()
cons_rep_lookup = counts_df_consensus_mm10.set_index('zmw')['repeat_bp'].to_dict()
group_lengths_wide_df = counts_df_consensus_mm10[['sample','strand','zmw', 'nDups', 'repeat_bp','repeat_number']]
group_lengths_wide_df['group_bp'] = None
group_lengths_wide_df['group_zmws'] = None

for k,v in consensus_dup_zmws_mm10.items():
    group_zmws = [k] + list(v)
    group_bp = [str(raw_rep_lookup[z]) for z in group_zmws]
    group_lengths_wide_df.loc[group_lengths_wide_df['zmw'] == f'{k}_consensus', 'group_bp'] = ','.join(group_bp)
    group_lengths_wide_df.loc[group_lengths_wide_df['zmw'] == f'{k}_consensus', 'group_zmws'] = ','.join(group_zmws)
group_lengths_wide_df.to_csv('htt_group_repeat_lengths_mm10.tsv', sep='\t', index = False)

# Output long df of per-dup length deviation from the consensus read
dev_rows = []
for k,v in consensus_dup_zmws_mm10.items():
    con_name = k + '_consensus'
    con_bp = cons_rep_lookup[con_name]
    group_zmws = [k] + list(v)
    for i in range(len(group_zmws)):
        dz = group_zmws[i]
        dup_bp = raw_rep_lookup[dz]
        pdl = [con_name, con_bp, dz, dup_bp, dup_bp-con_bp]
        dev_rows.append(pdl)
dev_df_mm10 = pd.DataFrame(dev_rows, columns = ['consensus_name','consensus_bp','raw_zmw','raw_bp','bp_deviation'])
mapping_dict = counts_df_consensus_mm10.set_index('zmw')['sample'].to_dict()
dev_df_mm10['sample'] = dev_df_mm10['consensus_name'].map(mapping_dict)
dev_df_mm10['Mode_Value'] = dev_df_mm10.groupby('consensus_name')['raw_bp'].transform(lambda x: x.mode().iloc[0])


dev_df_humanized.to_csv('group_bp_deviations_humanized.tsv', sep='\t', index = False)
dev_df_mm10.to_csv('group_bp_deviations_mm10.tsv', sep='\t', index = False)

