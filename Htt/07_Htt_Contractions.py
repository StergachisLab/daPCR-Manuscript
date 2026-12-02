import pysam
import pandas as pd
import re


"""
# Expected Gln and Pro in region
# inital Gln (CAG) tract: 113
# Proline region = 38 codons (including non Pro)
#     28 Pro
#     6 Gln
#     4 other

Reference sequence counts

ref_seq = 'CAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCA' \
'GCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCA' \
'GCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAACAGCCGCCACCGCCGCCGCCGCCGCCGCCGCCTCCTCAGCTTCCTCAGCCGCCGCCGCA' \
'GGCACAGCCGCTGCTGCCTCAGCCGCAGCCGCCCCCGCCGCCGCCCCCGCCGCCACCC'

TOP -----------
gln_AA_length: 113
pro_AA_length: 38
gln_count: 113
pro_count: 31 # (28 true proline, 3 non-pro overlaps)

BOTTOM -----------
gln_AA_length: 113
pro_AA_length: 38
gln_count: 113
pro_count: 28
"""


min_dist = 30
min_da = 8
padding = 10 # Padded interval

chrom = 'htt.exp'
rStart = 500
rEnd = 3831

Glutamine_start = 2170
Glutamine_end = 2508
Proline_start = 2509 # Includes a middle section with only 7/17 AAs being Proline
Proline_end = 2622

# Putative repeat seqs (modified & unmodified)
top_Gln = r"[CT]A[GA]"
bot_Gln = r"CA[GA]"
top_Pro = r"[CT][CT][ACGT]"
bot_Pro = r"CC[ACGT]"

# Including two codons to identify the beginning of the polyproline tract to overcome single bp errors
first_Pro_top = r"[CT][CT][GA][CT][CT][GA]"
first_Pro_bot = r"CC[GA]CC[GA]"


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


sample_names = ['HTT_m2Stri_PS01783_2004','HTT_m3Stri_PS01784_2005','HTT_m11Stri_PS01785_2006','HTT_m12Stri_PS01786_2007'] # Batch 1
sample_names2 = ['PS01354_Striatum_1', 'PS01357_Striatum_4', 'PS01360_Striatum_7', 'PS01363_Striatum_10'] # Batch 2
all_sample_names = sample_names + sample_names2


# Consensus reads --------------------------------------------------------------------
cons_bams_top = []
cons_bams_bottom = []

for i in range(len(sample_names2)):
   cons_bams_top.append(f'data/{sample_names[i]}/{sample_names[i]}_pbdup_TOP.consensus_aligned.bam')
   cons_bams_bottom.append(f'data/{sample_names[i]}/{sample_names[i]}_pbdup_BOTTOM.consensus_aligned.bam')
for i in range(len(sample_names2)):
   cons_bams_top.append(f'../expt4_HTT/data/{sample_names2[i]}/{sample_names2[i]}_pbdup_TOP.consensus_aligned.bam')
   cons_bams_bottom.append(f'../expt4_HTT/data/{sample_names2[i]}/{sample_names2[i]}_pbdup_BOTTOM.consensus_aligned.bam')


def count_repeats(bam, sample, strand, chrom, rStart, rEnd, rep_start, rep_end):
    # Return repeat info for humanized mouse striatum Htt
    min_dup = 3
    py_aln = pysam.AlignmentFile(bam, "rb")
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
                                    read_base = seq[mcoord]
                                    rep_seq += read_base
                            elif (pos[0] != None) and (pos[1] == None):
                                mcoord = pos[0]
                                if (mcoord >= rep_mol_start) & (mcoord <= rep_mol_end):
                                    read_base = seq[mcoord]
                                    rep_seq += read_base
                        trimmed_seq = rep_seq[padding:-padding]
                        # in trimmed repeat seq, count putative Gln & Pro codons
                        # Anchor seq in first CAG | TAG
                        if strand == "top":
                            first_gln = re.search(top_Gln, trimmed_seq).start()
                            first_pro = re.search(first_Pro_top, trimmed_seq).start()
                        elif strand == "bottom":
                            first_gln = re.search(bot_Gln, trimmed_seq).start()
                            first_pro = re.search(first_Pro_bot, trimmed_seq).start()
                        else:
                            return(None)
                        gln_seq = trimmed_seq[first_gln:first_pro]
                        pro_seq = trimmed_seq[first_pro:]
                        # Count Q and P AAs in each section of repeat sequence
                        if strand == "top":
                            gln_count = len(re.findall(top_Gln, gln_seq))
                            pro_count = len(re.findall(top_Pro, pro_seq))
                        elif strand == "bottom":
                            gln_count = len(re.findall(bot_Gln, gln_seq))
                            pro_count = len(re.findall(bot_Pro, pro_seq))
                        # Ensure the seq is anchored correctly to the Gln repeat start
                        if first_gln < 6:
                            rep_lengths.append([sample, strand, read.qname, ndups, len(trimmed_seq), len(trimmed_seq)/3, trimmed_seq, gln_seq, pro_seq, len(gln_seq)/3, len(pro_seq)/3, gln_count, pro_count])
    py_aln.close()
    return(rep_lengths)

# Capturing the full Gln + Pro repeat region
out_rows = []
for i in range(len(all_sample_names)):
    lt = count_repeats(cons_bams_top[i], all_sample_names[i], 'top', chrom, rStart, rEnd, Glutamine_start, Proline_end)
    lb = count_repeats(cons_bams_bottom[i], all_sample_names[i], 'bottom', chrom, rStart, rEnd, Glutamine_start, Proline_end)
    out_rows += lt
    out_rows += lb
header = ['sample', 'strand', 'zmw', 'nDups', 'repeat_bp', 'repeat_number', 'repeat_seq','glutamine_seq','proline_seq','gln_AA_length','pro_AA_length', 'gln_count_Q_seq', 'pro_count_P_seq']
gln_pro_counts_df = pd.DataFrame(out_rows, columns = header)


# Identify contracted reads ----------------------------------------------------

# min AA loss
min_contraction = 2

# Glutamine contraction
gln_cont = gln_pro_counts_df[gln_pro_counts_df['gln_AA_length'] <= (113-min_contraction)]

# Proline contraction
pro_cont = gln_pro_counts_df[gln_pro_counts_df['pro_AA_length'] <= (38-min_contraction)]

gln_cont['type'] = 'glutamine'
pro_cont['type'] = 'proline'
contraction_df = pd.concat([gln_cont, pro_cont])


# Process raw_reads to see spread of each contracted duplicate group ---------------------------------------------

# Raw reads --------------------------------------------------------------------
raw_bams_top = []
raw_bams_bottom = []

for i in range(len(sample_names2)):
   raw_bams_top.append(f'data/{sample_names[i]}/{sample_names[i]}_daPCR.mm10.q111.fa_aligned_TOP.bam')
   raw_bams_bottom.append(f'data/{sample_names[i]}/{sample_names[i]}_daPCR.mm10.q111.fa_aligned_BOTTOM.bam')
for i in range(len(sample_names2)):
   raw_bams_top.append(f'../expt4_HTT/data/{sample_names2[i]}/{sample_names2[i]}_daPCR.mm10.q111.fa_aligned_TOP.bam')
   raw_bams_bottom.append(f'../expt4_HTT/data/{sample_names2[i]}/{sample_names2[i]}_daPCR.mm10.q111.fa_aligned_BOTTOM.bam')


def count_repeats_Raw(bam, sample, strand, chrom, rStart, rEnd, rep_start, rep_end):
    # based on the proportion of C->T & G->A determine the strand acted upon by DddA
    # only counting single base substitutions
    py_aln = pysam.AlignmentFile(bam, "rb")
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
                    # Extract repeat region sequence
                    rep_seq = ''
                    for pos in pair:
                        if (pos[0] != None) and (pos[1] != None):
                            mcoord = pos[0]
                            ref_coord = pos[1] + 1
                            if (ref_coord >= rep_start-padding) and (ref_coord <= rep_end+padding):
                                read_base = seq[mcoord]
                                rep_seq += read_base
                        elif (pos[0] != None) and (pos[1] == None):
                            mcoord = pos[0]
                            if (mcoord >= rep_mol_start) & (mcoord <= rep_mol_end):
                                read_base = seq[mcoord]
                                rep_seq += read_base
                    trimmed_seq = rep_seq[padding:-padding]
                    # in trimmed repeat seq, count putative Gln & Pro codons
                    # Anchor seq in first CAG | TAG
                    if strand == "top":
                        gln_search = re.search(top_Gln, trimmed_seq)
                        pro_search = re.search(first_Pro_top, trimmed_seq)
                    elif strand == "bottom":
                        gln_search = re.search(bot_Gln, trimmed_seq)
                        pro_search = re.search(first_Pro_bot, trimmed_seq)
                    else:
                        return(None)
                    if gln_search != None and pro_search != None:
                        first_gln = gln_search.start()
                        first_pro = pro_search.start()
                    else:
                        continue
                    gln_seq = trimmed_seq[first_gln:first_pro]
                    pro_seq = trimmed_seq[first_pro:]
                    # Count Q and P AAs in each section of repeat sequence
                    if strand == "top":
                        gln_count = len(re.findall(top_Gln, gln_seq))
                        pro_count = len(re.findall(top_Pro, pro_seq))
                    elif strand == "bottom":
                        gln_count = len(re.findall(bot_Gln, gln_seq))
                        pro_count = len(re.findall(bot_Pro, pro_seq))
                    # Ensure the seq is anchored correctly to the Gln repeat start
                    if first_gln < 6:
                        rep_lengths.append([sample, strand, read.qname, len(trimmed_seq), len(trimmed_seq)/3, trimmed_seq, gln_seq, pro_seq, len(gln_seq)/3, len(pro_seq)/3, gln_count, pro_count])
    py_aln.close()
    return(rep_lengths)

out_rows_raw = []
for i in range(len(all_sample_names)):
    lt = count_repeats_Raw(raw_bams_top[i], all_sample_names[i], 'top', chrom, rStart, rEnd, Glutamine_start, Proline_end)
    lb = count_repeats_Raw(raw_bams_bottom[i], all_sample_names[i], 'bottom', chrom, rStart, rEnd, Glutamine_start, Proline_end)
    out_rows_raw += lt
    out_rows_raw += lb
header_raw = ['sample', 'strand', 'zmw', 'repeat_bp', 'repeat_number', 'repeat_seq','glutamine_seq','proline_seq','gln_AA_length','pro_AA_length', 'gln_count_Q_seq', 'pro_count_P_seq']
gln_pro_counts_df_raw = pd.DataFrame(out_rows_raw, columns = header_raw)


# Associate raw and consensus reads
humanized_dup_groups_b1 = pd.read_csv('htt_group_repeat_lengths_Humanized.tsv', sep="\t")
humanized_dup_groups_b2 = pd.read_csv('../expt4_HTT/htt_group_repeat_lengths_Humanized.tsv', sep="\t")
humanized_dup_groups = pd.concat([humanized_dup_groups_b1, humanized_dup_groups_b2])

contracted_cons = set(contraction_df['zmw'])

raw_to_cons_dict = dict()
for row in humanized_dup_groups.iterrows():
    cons = row[1]['zmw']
    raw = row[1]['group_zmws'].split(',')
    if cons in contracted_cons:
        for r in raw:
            raw_to_cons_dict[r] = cons

# Confirm that raw reads largely agree on presence / absence of contractions -----------------------------
contraction_raw = gln_pro_counts_df_raw[gln_pro_counts_df_raw['zmw'].isin(raw_to_cons_dict.keys())]
contraction_raw['consensus'] = contraction_raw["zmw"].map(raw_to_cons_dict)
contraction_raw['cons_gln_AA'] = contraction_raw['consensus'].map(contraction_df.set_index('zmw')['gln_AA_length'])
contraction_raw['cons_pro_AA'] = contraction_raw['consensus'].map(contraction_df.set_index('zmw')['pro_AA_length'])

# More than half of the raw reads must agree with the consensus
filter_groups = []
agree_cutoff = 0.5
for group in contraction_raw.groupby('consensus'):
    cons_pro = group[1]['cons_pro_AA'].iloc[0]
    n_pro_agree = len([r for r in group[1]['pro_AA_length'] if r == cons_pro])
    if (n_pro_agree/len(group[1])) <= agree_cutoff:
        filter_groups.append(group[0])

# filter out inconsistent groups
contraction_df = contraction_df[~contraction_df['zmw'].isin(filter_groups)]
contraction_raw = contraction_raw[~contraction_raw['consensus'].isin(filter_groups)]
raw_to_cons_dict = {k: v for k, v in raw_to_cons_dict.items() if v not in filter_groups}

# Add group tags to raw + consensus BAMs to extract contracted read groups ---------------------------------------------
raw_gln_AA_dict = dict(zip(gln_pro_counts_df_raw["zmw"], gln_pro_counts_df_raw["gln_AA_length"]))
raw_pro_AA_dict = dict(zip(gln_pro_counts_df_raw["zmw"], gln_pro_counts_df_raw["pro_AA_length"]))
cons_gln_AA_dict = dict(zip(gln_pro_counts_df["zmw"], gln_pro_counts_df["gln_AA_length"]))
cons_pro_AA_dict = dict(zip(gln_pro_counts_df["zmw"], gln_pro_counts_df["pro_AA_length"]))
cont_type_dict = dict(zip(contraction_df["zmw"], contraction_df["type"]))

# Add sample tags
sample_ages = {'HTT_m2Stri_PS01783_2004': 'm3',
               'HTT_m3Stri_PS01784_2005': 'm3',
               'HTT_m11Stri_PS01785_2006': 'm12',
               'HTT_m12Stri_PS01786_2007': 'm12',
               'PS01354_Striatum_1': 'm3',
               'PS01357_Striatum_4': 'm6',
               'PS01360_Striatum_7': 'm9',
               'PS01363_Striatum_10': 'm12'}

gln_pro_counts_df_raw['age'] = gln_pro_counts_df_raw["sample"].map(sample_ages)
gln_pro_counts_df['age'] = gln_pro_counts_df["sample"].map(sample_ages)
contraction_df['age'] = contraction_df['zmw'].map(gln_pro_counts_df.set_index('zmw')['age'])
contraction_raw['age'] = contraction_raw['zmw'].map(gln_pro_counts_df_raw.set_index('zmw')['age'])

raw_age_dict = dict(zip(gln_pro_counts_df_raw["zmw"], gln_pro_counts_df_raw["age"]))
cons_age_dict = dict(zip(gln_pro_counts_df["zmw"], gln_pro_counts_df["age"]))
raw_sample_dict = dict(zip(gln_pro_counts_df_raw["zmw"], gln_pro_counts_df_raw["sample"]))
cons_sample_dict = dict(zip(gln_pro_counts_df["zmw"], gln_pro_counts_df["sample"]))


# Save contraction DFs
gln_pro_counts_df.to_csv('Gln_Pro_htt_repeat_counts.tsv', sep='\t', index = False)
gln_pro_counts_df_raw.to_csv('Gln_Pro_htt_repeat_counts_RAW.tsv', sep='\t', index = False)
contraction_df.to_csv('Contraction_Htt_consensus_reads.tsv', sep="\t", index = False)
contraction_raw.to_csv('Contraction_Htt_raw_reads.tsv', sep="\t", index = False)


# Create new BAM
new_bam = 'Contracted_Htt_reads.bam'
top_bam = pysam.AlignmentFile(cons_bams_top[0], "rb")

# Add RAW reads to BAM & add "cr" tag to group by consensus read (duplicate group)
with pysam.AlignmentFile(new_bam, "wb", template=top_bam) as contracted_bam:
    for i in range(len(raw_bams_top)):
        top_bam = pysam.AlignmentFile(raw_bams_top[i], "rb")
        bottom_bam = pysam.AlignmentFile(raw_bams_bottom[i], "rb")
        top_cons_bam = pysam.AlignmentFile(cons_bams_top[i], "rb")
        bottom_cons_bam = pysam.AlignmentFile(cons_bams_bottom[i], "rb")
        for read in top_bam:
            if read.qname in raw_to_cons_dict.keys():
                if read.is_secondary == False and read.is_supplementary == False:
                    cons_zmw = raw_to_cons_dict[read.qname]
                    read.set_tag('cr', cons_zmw)
                    read.set_tag('st', 'CT')
                    read.set_tag('gr', raw_gln_AA_dict[read.qname])
                    read.set_tag('pr', raw_pro_AA_dict[read.qname])
                    read.set_tag('ct', cont_type_dict[cons_zmw])
                    read.set_tag('ag', raw_age_dict[read.qname])
                    read.set_tag('sa', raw_sample_dict[read.qname])
                    contracted_bam.write(read)
        for read in bottom_bam:
            if read.qname in raw_to_cons_dict.keys():
                if read.is_secondary == False and read.is_supplementary == False:
                    cons_zmw = raw_to_cons_dict[read.qname]
                    read.set_tag('cr', cons_zmw)
                    read.set_tag('st', 'GA')
                    read.set_tag('gr', raw_gln_AA_dict[read.qname])
                    read.set_tag('pr', raw_pro_AA_dict[read.qname])
                    read.set_tag('ct', cont_type_dict[cons_zmw])
                    read.set_tag('ag', raw_age_dict[read.qname])
                    read.set_tag('sa', raw_sample_dict[read.qname])
                    contracted_bam.write(read)
        # Add consensus reads to BAM
        for read in top_cons_bam:
            if read.qname in raw_to_cons_dict.values():
                if read.is_secondary == False and read.is_supplementary == False:
                    read.set_tag('cr', read.qname)
                    read.set_tag('st', 'CT')
                    read.set_tag('gr', cons_gln_AA_dict[read.qname])
                    read.set_tag('pr', cons_pro_AA_dict[read.qname])
                    read.set_tag('ct', cont_type_dict[read.qname])
                    read.set_tag('ag', cons_age_dict[read.qname])
                    read.set_tag('sa', cons_sample_dict[read.qname])
                    contracted_bam.write(read)
        for read in bottom_cons_bam:
            if read.qname in raw_to_cons_dict.values():
                if read.is_secondary == False and read.is_supplementary == False:
                    read.set_tag('cr', read.qname)
                    read.set_tag('st', 'GA')
                    read.set_tag('gr', cons_gln_AA_dict[read.qname])
                    read.set_tag('pr', cons_pro_AA_dict[read.qname])
                    read.set_tag('ct', cont_type_dict[read.qname])
                    read.set_tag('ag', cons_age_dict[read.qname])
                    read.set_tag('sa', cons_sample_dict[read.qname])
                    contracted_bam.write(read)
        top_bam.close()
        bottom_bam.close()
        top_cons_bam.close()
        bottom_cons_bam.close()

