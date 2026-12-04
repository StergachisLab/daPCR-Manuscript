import pandas as pd
import os
from glob import glob
import pysam
import csv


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

bc_dict = dict()
with open('expt2_REPEAT_bc_manifest.csv') as fr:
    reader = csv.reader(fr)
    for row in reader:
        bc_dict['bc'+row[2]] = f'{row[1]}_{row[0]}_bc{row[2]}'

library_counts = {sname:{'Raw':0, 'Aligned':0, 'Target':0, 'MinDA':0, 'Consensus':0, 'MinDup3':0} for sname in bc_dict.values() if sname.startswith('Ex')}
regions = {'Ex9':{'start':179214924, 'end':179218918}, 'Ex20':{'start':179229955, 'end':179234791}}


# Unaligned BAMs -------------------------------
raw_bams = []
for bc in bc_dict.keys():
    f = glob(f'data/hifi_reads/*{bc}.bam')
    raw_bams.append(os.path.abspath(f[0]))

for bam in raw_bams:
    bc = os.path.basename(bam).split('.')[-2]
    sname = bc_dict[bc]
    if sname.startswith('Ex'):
        region = sname.split('_')[0]
        py_bam = pysam.AlignmentFile(bam, "rb", check_sq=False)
        for read in py_bam:
            if read.is_secondary == False and read.is_supplementary == False:
                library_counts[sname]['Raw'] += 1

# Aligned & On-Target -------------------------------
min_dist = 30
aligned_bams = sorted(glob('data/*/Ex*.fa_aligned.bam'))
for bam in aligned_bams:
    sname = '_'.join(os.path.basename(bam).split('_')[:4])
    if sname.startswith('Ex'):
        region = sname.split('_')[0]
        py_bam = pysam.AlignmentFile(bam, "rb")
        for read in py_bam:
            if read.is_secondary == False and read.is_supplementary == False:
                library_counts[sname]['Aligned'] += 1
                if abs(regions[region]['start'] - read.reference_start) <= min_dist*2 and abs(regions[region]['end'] - read.reference_end) <= min_dist*2:
                    library_counts[sname]['Target'] += 1

# Strand Assigned -------------------------------
raw_bams_top = sorted(glob('data/*/Ex*.fa_aligned_TOP.bam'))
raw_bams_bottom = sorted(glob('data/*/Ex*.fa_aligned_BOTTOM.bam'))

for i in range(len(raw_bams_top)):
    sname = '_'.join(os.path.basename(raw_bams_top[i]).split('_')[:4])
    region = sname.split('_')[0]
    py_top = pysam.AlignmentFile(raw_bams_top[i], "rb")
    for read in py_top.fetch('chr3', regions[region]['start'], regions[region]['end']):
        if read.is_secondary == False and read.is_supplementary == False:
            library_counts[sname]['MinDA'] += 1
    py_bottom = pysam.AlignmentFile(raw_bams_bottom[i], "rb")
    for read in py_bottom.fetch('chr3', regions[region]['start'], regions[region]['end']):
        if read.is_secondary == False and read.is_supplementary == False:
            library_counts[sname]['MinDA'] += 1

# Consensus Reads -------------------------------
min_dups = 3
top_bams = sorted(glob('data/*/*_pbdup_TOP.consensus_aligned.bam'))
bot_bams = sorted(glob('data/*/*_pbdup_BOTTOM.consensus_aligned.bam'))

for i in range(len(top_bams)):
    sname = '_'.join(os.path.basename(top_bams[i]).split('_')[:4])
    region = sname.split('_')[0]
    py_top = pysam.AlignmentFile(top_bams[i], "rb")
    for read in py_top.fetch('chr3', regions[region]['start'], regions[region]['end']):
        if read.is_secondary == False and read.is_supplementary == False:
            if abs(regions[region]['start'] - read.reference_start) <= min_dist*2 and abs(regions[region]['end'] - read.reference_end) <= min_dist*2:
                library_counts[sname]['Consensus'] += 1
                dup_count = read.get_tag('dc')
                if dup_count >= min_dups:
                    library_counts[sname]['MinDup3'] += 1
    py_bottom = pysam.AlignmentFile(bot_bams[i], "rb")
    for read in py_bottom.fetch('chr3', regions[region]['start'], regions[region]['end']):
        if read.is_secondary == False and read.is_supplementary == False:
            if abs(regions[region]['start'] - read.reference_start) <= min_dist*2 and abs(regions[region]['end'] - read.reference_end) <= min_dist*2:
                library_counts[sname]['Consensus'] += 1
                dup_count = read.get_tag('dc')
                if dup_count >= min_dups:
                    library_counts[sname]['MinDup3'] += 1


df = pd.DataFrame(library_counts).T
df.index.set_names('Library', inplace=True)

df.to_csv('read_count_stats.tsv', sep="\t")
