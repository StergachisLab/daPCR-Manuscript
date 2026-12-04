from glob import glob
import os
import pandas as pd
import pysam


top_dups = sorted(glob('data/*/PS*_pbdup_TOP.fa'))
bottom_dups = sorted(glob('data/*/PS*_pbdup_BOTTOM.fa'))

snames = []

out_rows = []
for i in range(len(top_dups)):
    sname = '_'.join(os.path.basename(top_dups[i]).split('_')[:3])
    snames.append(sname)
    with open(top_dups[i]) as fr:
        for line in fr:
            if line.startswith('>'):
                header = line.strip()
                n_dup = header.split(' ')
                if len(n_dup) == 1:
                    out_rows.append([sname, 'top', 1])
                else:
                    out_rows.append([sname, 'top', int(n_dup[1].lstrip('ds:i:'))])
    with open(bottom_dups[i]) as fr:
        for line in fr:
            if line.startswith('>'):
                header = line.strip()
                n_dup = header.split(' ')
                if len(n_dup) == 1:
                    out_rows.append([sname, 'bottom', 1])
                else:
                    out_rows.append([sname, 'bottom', int(n_dup[1].lstrip('ds:i:'))])

df = pd.DataFrame(out_rows, columns=['Sample','Strand','Duplicates'])
df.to_csv('duplicate_read_counts.csv', index=False)


# Read Count metrics -------------------------------------------------------------------
"""
For each library, quantify the number of reads in each category:
    Total raw unaligned reads
    Aligned reads
    On-target reads
    Reads meeting the minimum deamination cutoff & with an assigned strand
    Primary reads in Dup 3
    Consensus reads
    Consensus reads with at leave 3 duplicates
"""

library_counts = {sname:{'Raw':0, 'Aligned':0, 'Target':0, 'MinDA':0, 'Consensus':0, 'MinDup3':0} for sname in snames}

regions = {'Ex9':{'start':179214924, 'end':179218918}, 'Ex20':{'start':179229955, 'end':179234791}}


# Unaligned BAMs -------------------------------
raw_bams = []
for f in sorted(glob(f'data/PS*.MERGED.bam')):
    raw_bams.append(os.path.abspath(f))

for bam in raw_bams:
    ps_num = os.path.basename(bam).split('_')[0]
    samp = '_'.join(os.path.basename(bam).split('_')[4:6])
    sname = f'{ps_num}_{samp}'
    py_bam = pysam.AlignmentFile(bam, "rb", check_sq=False)
    for read in py_bam:
        if read.is_secondary == False and read.is_supplementary == False:
            library_counts[sname]['Raw'] += 1

# Aligned & On-Target -------------------------------
min_dist = 30
aligned_bams = sorted(glob('data/*/PS*.fa_aligned.bam'))
for bam in aligned_bams:
    sname = '_'.join(os.path.basename(bam).split('_')[:3])
    py_bam = pysam.AlignmentFile(bam, "rb")
    for read in py_bam:
        if read.is_secondary == False and read.is_supplementary == False:
            library_counts[sname]['Aligned'] += 1
            Ex9 = False
            Ex20 = False
            if abs(regions['Ex9']['start'] - read.reference_start) <= min_dist*2 and abs(regions['Ex9']['end'] - read.reference_end) <= min_dist*2:
                Ex9 = True
            elif abs(regions['Ex20']['start'] - read.reference_start) <= min_dist*2 and abs(regions['Ex20']['end'] - read.reference_end) <= min_dist*2:
                Ex20 = True
            if Ex9 or Ex20:
                library_counts[sname]['Target'] += 1

# Strand Assigned -------------------------------
raw_bams_top = sorted(glob('data/*/PS*.fa_aligned_TOP.bam'))
raw_bams_bottom = sorted(glob('data/*/PS*.fa_aligned_BOTTOM.bam'))

for i in range(len(raw_bams_top)):
    sname = '_'.join(os.path.basename(raw_bams_top[i]).split('_')[:3])
    py_top = pysam.AlignmentFile(raw_bams_top[i], "rb")
    for read in py_top.fetch('chr3', regions['Ex9']['start'], regions['Ex9']['end']):
        if read.is_secondary == False and read.is_supplementary == False:
            library_counts[sname]['MinDA'] += 1
    for read in py_top.fetch('chr3', regions['Ex20']['start'], regions['Ex20']['end']):
        if read.is_secondary == False and read.is_supplementary == False:
            library_counts[sname]['MinDA'] += 1
    # BOTTOM Strand
    py_bottom = pysam.AlignmentFile(raw_bams_bottom[i], "rb")
    for read in py_bottom.fetch('chr3', regions['Ex9']['start'], regions['Ex9']['end']):
        if read.is_secondary == False and read.is_supplementary == False:
            library_counts[sname]['MinDA'] += 1
    for read in py_bottom.fetch('chr3', regions['Ex20']['start'], regions['Ex20']['end']):
        if read.is_secondary == False and read.is_supplementary == False:
            library_counts[sname]['MinDA'] += 1


# Consensus Reads -------------------------------
min_dups = 3
top_bams = sorted(glob('data/*/*_pbdup_TOP.consensus_aligned.bam'))
bot_bams = sorted(glob('data/*/*_pbdup_BOTTOM.consensus_aligned.bam'))

for i in range(len(top_bams)):
    sname = '_'.join(os.path.basename(top_bams[i]).split('_')[:3])
    py_top = pysam.AlignmentFile(top_bams[i], "rb")
    for read in py_top.fetch('chr3', regions['Ex9']['start'], regions['Ex9']['end']):
        if read.is_secondary == False and read.is_supplementary == False:
            if abs(regions['Ex9']['start'] - read.reference_start) <= min_dist*2 and abs(regions['Ex9']['end'] - read.reference_end) <= min_dist*2:
                library_counts[sname]['Consensus'] += 1
                dup_count = read.get_tag('dc')
                if dup_count >= min_dups:
                    library_counts[sname]['MinDup3'] += 1
    for read in py_top.fetch('chr3', regions['Ex20']['start'], regions['Ex20']['end']):
        if read.is_secondary == False and read.is_supplementary == False:
            if abs(regions['Ex20']['start'] - read.reference_start) <= min_dist*2 and abs(regions['Ex20']['end'] - read.reference_end) <= min_dist*2:
                library_counts[sname]['Consensus'] += 1
                dup_count = read.get_tag('dc')
                if dup_count >= min_dups:
                    library_counts[sname]['MinDup3'] += 1
    # BOTTOM Strand     
    py_bottom = pysam.AlignmentFile(bot_bams[i], "rb")
    for read in py_bottom.fetch('chr3', regions['Ex9']['start'], regions['Ex9']['end']):
        if read.is_secondary == False and read.is_supplementary == False:
            if abs(regions['Ex9']['start'] - read.reference_start) <= min_dist*2 and abs(regions['Ex9']['end'] - read.reference_end) <= min_dist*2:
                library_counts[sname]['Consensus'] += 1
                dup_count = read.get_tag('dc')
                if dup_count >= min_dups:
                    library_counts[sname]['MinDup3'] += 1
    for read in py_bottom.fetch('chr3', regions['Ex20']['start'], regions['Ex20']['end']):
        if read.is_secondary == False and read.is_supplementary == False:
            if abs(regions['Ex20']['start'] - read.reference_start) <= min_dist*2 and abs(regions['Ex20']['end'] - read.reference_end) <= min_dist*2:
                library_counts[sname]['Consensus'] += 1
                dup_count = read.get_tag('dc')
                if dup_count >= min_dups:
                    library_counts[sname]['MinDup3'] += 1

df = pd.DataFrame(library_counts).T
df.index.set_names('Library', inplace=True)
df.to_csv('read_count_stats.tsv', sep="\t")


# Consensus read counts per target --------------------------------------------------------------

# All Consensus reads
cons_dfs = []
counts_files = sorted(glob(f'data/*/PS*_daPCR_baseCounts.tsv'))
for cf in counts_files:
    sname = cf.split('/')[1]
    df = pd.read_csv(cf, sep = '\t')
    df.insert(0, 'sample', sname)
    cons_dfs.append(df)
cons_df_merged = pd.concat(cons_dfs)

cons_df_merged['total'] = cons_df_merged[['top_A','top_C','top_G','top_T','bottom_A','bottom_C','bottom_G','bottom_T']].sum(1)
cons_df_merged['exon'] = 'UNK'
cons_df_merged.loc[(cons_df_merged['position'] >= 179214924) & (cons_df_merged['position'] <= 179218918), 'exon'] = 'Ex9'
cons_df_merged.loc[(cons_df_merged['position'] >= 179229955) & (cons_df_merged['position'] <= 179234791), 'exon'] = 'Ex20'

cons_median = cons_df_merged.groupby(['sample','exon'])['total'].median().reset_index()
cons_median.rename(columns={'total': 'all_consensus'}, inplace=True)


# Min Dup 3
dfs_MinDups = []
counts_files_MinDup = sorted(glob(f'data/*/PS*_daPCR_baseCounts_minDup-3.tsv'))
for cf in counts_files_MinDup:
    sname = cf.split('/')[1]
    df = pd.read_csv(cf, sep = '\t')
    df.insert(0, 'sample', sname)
    dfs_MinDups.append(df)
minDup_df_merged = pd.concat(dfs_MinDups)

minDup_df_merged['total'] = minDup_df_merged[['top_A','top_C','top_G','top_T','bottom_A','bottom_C','bottom_G','bottom_T']].sum(1)
minDup_df_merged = minDup_df_merged[minDup_df_merged['total'] > 10]

minDup_df_merged['exon'] = 'UNK'
minDup_df_merged.loc[(minDup_df_merged['position'] >= 179214924) & (minDup_df_merged['position'] <= 179218918), 'exon'] = 'Ex9'
minDup_df_merged.loc[(minDup_df_merged['position'] >= 179229955) & (minDup_df_merged['position'] <= 179234791), 'exon'] = 'Ex20'

minDup_median = minDup_df_merged.groupby(['sample','exon'])['total'].median().reset_index()
minDup_median.rename(columns={'total': 'MinDup_consensus'}, inplace=True)


# Merge 
out_df = pd.merge(cons_median, minDup_median, on=['sample','exon'], how='inner')
out_df['all_consensus'] = out_df['all_consensus'].astype(int)
out_df['MinDup_consensus'] = out_df['MinDup_consensus'].astype(int)
out_df['MinDup_prop'] = out_df['MinDup_consensus'] / out_df['all_consensus']

out_df.to_csv('consensus_median_counts_by_region.tsv', sep='\t', index=False)



# Deamination rates per aligned read per sample ---------------------------------------------------------

min_dist = 30
cutoff = 0.8

def determine_da_strand_MD(read_obj, cutoff):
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
    if c+g == 0:
        return('none', 0)
    elif c/(c+g) >= cutoff:
        return('CT', c)
    elif g/(c+g) >= cutoff:
        return('GA', g)
    else:
        return('undetermined', 0)
    

out_rows = []

bam_files = sorted(glob('data/*/PS*.fa_aligned.bam'))

for bam_path in bam_files:
    sample = '_'.join(os.path.basename(bam_path).split('_')[0:3])
    bam = pysam.AlignmentFile(bam_path, "rb")
    for k,v in regions.items():
        for read in bam.fetch('chr3', v['start'], v['end']):
            if read.is_secondary == False and read.is_supplementary == False:
                # confirm read is within one of the target regions
                on_target = False
                if abs(v['start'] - read.reference_start) <= min_dist:
                    if abs(v['end'] - read.reference_end) <= min_dist:
                        on_target = True
                if on_target:
                    strand,n_da = determine_da_strand_MD(read, cutoff)
                    out_rows.append([sample, k, strand, n_da])
        print(f'COMPLETED: {sample} {k}')
    bam.close()

df = pd.DataFrame(out_rows, columns=['Sample','Exon','Strand','Deaminations'])

df.to_csv('deaminations_per_raw_read.tsv', sep = "\t", index=False)

