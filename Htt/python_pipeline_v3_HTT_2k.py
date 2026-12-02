import argparse
import subprocess
import os
import sys
import pysam
import csv
import pyabpoa as pa
from collections import defaultdict
import pandas as pd
import gzip


# parse command line arguments
parser = argparse.ArgumentParser(description = "Pipeline for processing PacBio HiFi daPCR data and quantifying VAF.")
parser.add_argument("-b", "--bam", required = True, metavar = '', help = "path to daPCR unaligned BAM")
parser.add_argument("-t", "--target", required = True, metavar = '', help = "BED file containing target regions")
parser.add_argument("-n", "--name", required = True, metavar = '', help = "sample name to use as prefix in the output files")
parser.add_argument("-o", "--output", required = True, metavar = '', help = "output directory")
parser.add_argument("-r", "--reference", required = True, metavar = '', help = "reference genome fasta")
parser.add_argument("-c", "--cpu", required = True, metavar = '', help = "Number of CPUs to use.")
parser.add_argument("-m", "--min_da", required = False, metavar = '', help = "Minimum number of identified deamination events")
parser.add_argument("-d", "--distance", required = False, metavar = '', help = "Minimum required distance in bp of aligned read from start or end of a target region")
parser.add_argument("-i", "--percent_id", required = False, metavar = '', help = "Minimum percent identity for pbmarkdup to group sequences as duplicates.")

args = parser.parse_args()

sample_name = args.name

if args.min_da:
    min_da = float(args.min_da)
else:
    min_da = 5

if args.distance:
    min_dist = int(args.distance)
else:
    min_dist = 30

ncpu = int(args.cpu)

# Percent identity for read identification with pbmarkdup
if args.percent_id:
    dup_perc = float(args.percent_id)
else:
    dup_perc = 99.8

# proportion of CT or GA cutoff for identifying the read strand
cutoff = 0.8

# End length for pbmarkdup
end_len = 1000


# ensure that all user provided files exit
in_bam = os.path.abspath(args.bam)
if not os.path.isfile(in_bam):
    sys.exit(f'Cannot access input BAM file {in_bam}')
ref_fasta = os.path.abspath(args.reference)
if not os.path.isfile(ref_fasta):
    sys.exit(f'Cannot access reference assembly fasta file: {ref_fasta}')
target_BED = os.path.abspath(args.target)
if not os.path.isfile(target_BED):
    sys.exit(f'Cannot access target region BED file: {target_BED}')


# if output dir does not exist, create it
out_dir = args.output
if not os.path.isdir(out_dir):
    os.mkdir(out_dir)


# 1) Align raw reads to ref --------------------------------------------------------------------
align_bam = f'{out_dir}/{sample_name}_daPCR.{os.path.basename(ref_fasta)}_aligned.bam'
shell_command = f'bash -c "minimap2 -t {ncpu} -I 8G --MD -Y -y -a -x map-pb {ref_fasta} <(samtools fastq -T \'MD,RG\' {in_bam}) | samtools sort > {align_bam}"'
output = subprocess.run(shell_command, shell=True, check=True, capture_output=True, text=True)
shell_command = f'samtools index {align_bam}'
output = subprocess.run(shell_command, shell=True, check=True, capture_output=True, text=True)


# 2) Filter aligned BAM for primary reads starting and ending within N bp of one of the input target regions. --------------------------------------------------------------------

# Read in target regions from BED
regions = dict()
with open(target_BED) as fr:
    reader = csv.reader(fr, delimiter="\t")
    for line in reader:
        k = line[0].strip()
        if k not in regions.keys():
            regions[k] = {'starts':[], 'ends':[]}
        regions[k]['starts'].append(int(line[1]))
        regions[k]['ends'].append(int(line[2]))


# 3) Predict the strand for each read. Filter reads for the number of deamiantions. Output aligned reads (raw basecalls) to Top & Bottom strand BAMs. --------------------------------------------------------------------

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

top_bname = align_bam.replace('.bam','_TOP.bam')
bottom_bname = align_bam.replace('.bam','_BOTTOM.bam')

# Trim min_dist bases from either side of the read before calling duplicate reads
top_seqs = {}
bottom_seqs = {}

# predict target region of library
region_counts = {}
for chrom,coords in regions.items():
    for i in range(len(regions[chrom]['starts'])):
        reg_key = f'{chrom}:{regions[chrom]['starts'][i]}:{regions[chrom]['ends'][i]}'
        region_counts[reg_key] = 0

bam = pysam.AlignmentFile(align_bam, "rb")
top_bam = pysam.AlignmentFile(top_bname, "wb", template=bam)
bottom_bam = pysam.AlignmentFile(bottom_bname, "wb", template=bam)
for read in bam:
    if read.is_secondary == False and read.is_supplementary == False:
        # confirm read is within one of the target regions and full length
        on_target = False
        chrom = read.reference_name
        if chrom in regions.keys():
            for i in range(len(regions[chrom]['starts'])):
                if abs(regions[chrom]['starts'][i] - read.reference_start) <= min_dist:
                    if abs(regions[chrom]['ends'][i] - read.reference_end) <= min_dist:
                        on_target = True
                        region_counts[f'{chrom}:{regions[chrom]['starts'][i]}:{regions[chrom]['ends'][i]}'] += 1
                        break
        if on_target:
            strand,n_da = determine_da_strand_MD(read, cutoff)
            MD = read.get_tag('MD')
            # write raw read to new BAM by strand
            if strand == 'CT' and n_da >= min_da:
                top_bam.write(read)
                top_seqs[read.qname] = read.query_sequence[min_dist:-min_dist]
            elif strand == 'GA' and n_da >= min_da:
                bottom_bam.write(read)
                bottom_seqs[read.qname] = read.query_sequence[min_dist:-min_dist]
bam.close()
top_bam.close()
bottom_bam.close()

# index aligned BAMs
output = subprocess.run(f'samtools index {top_bname}', shell=True, check=True, capture_output=True, text=True)
output = subprocess.run(f'samtools index {bottom_bname}', shell=True, check=True, capture_output=True, text=True)


# 4) Identify duplicate reads --------------------------------------------------------------------

top_fasta = top_bname.replace('.bam','.fasta.gz')
bottom_fasta = bottom_bname.replace('.bam','.fasta.gz')

with gzip.open(top_fasta, 'wt') as fout:
    for z,s in top_seqs.items():
        fout.write(f'>{z}\n')
        fout.write(f'{s}\n')
with gzip.open(bottom_fasta, 'wt') as fout:
    for z,s in bottom_seqs.items():
        fout.write(f'>{z}\n')
        fout.write(f'{s}\n')

pbdup_top = f'{out_dir}/{sample_name}_pbdup_TOP.fa'
dup_top = f'{out_dir}/{sample_name}_duplicates_TOP.fa'
pbdup_bot = f'{out_dir}/{sample_name}_pbdup_BOTTOM.fa'
dup_bot = f'{out_dir}/{sample_name}_duplicates_BOTTOM.fa'

pb_command_t = f'pbmarkdup -j {ncpu} --log-level INFO --end-length {end_len} --min-id-perc {dup_perc} --log-file {out_dir}/{sample_name}_TOP_pbmarkdup_info.log {top_fasta} {pbdup_top} --dup-file {dup_top}'
pb_command_b = f'pbmarkdup -j {ncpu} --log-level INFO --end-length {end_len} --min-id-perc {dup_perc} --log-file {out_dir}/{sample_name}_BOTTOM_pbmarkdup_info.log {bottom_fasta} {pbdup_bot} --dup-file {dup_bot}'
output = subprocess.run(pb_command_t, shell=True, check=True, capture_output=True, text=True)
output = subprocess.run(pb_command_b, shell=True, check=True, capture_output=True, text=True)


# 5) Collapse dup reads into consensus reads --------------------------------------------------------------------

# Duplicates file does not contain the unique read (contains DS - 1 reads)
reg_chrom,reg_start,reg_end = max(region_counts, key=region_counts.get).split(':')
reg_start = int(reg_start)
reg_end = int(reg_end)

consensus_top = top_bname.replace('.bam','.consensus.fasta')
consensus_bot = bottom_bname.replace('.bam','.consensus.fasta')


def extract_dup_groups(unique_fa, dup_fa):
    reads = defaultdict(list)
    with open(unique_fa) as uniq:
        for line in uniq:
            if line.startswith('>'):
                header = line.strip()
                zmw = header.split(' ')[0].lstrip('>')
            else:
                seq = line.strip()
                reads[zmw].append(seq)
    with open(dup_fa) as dup:
        for line in dup:
            if line.startswith('>'):
                header = line.strip()
                zmw = header.split(' ')[0]
                group_key = header.split(' ')[1].lstrip('du:Z:')
            else:
                seq = line.strip()
                reads[group_key].append(seq)
    return(reads)

def abpoa_MSA(seq_list):
    # abPOA implementation.
    """Takes list of sequences as input and returns abPOA consensus and MSA.
    Uses abPOA built-in consensus generator"""
    aligner = pa.msa_aligner()
    alignment = aligner.msa(seq_list, out_cons=True, out_msa=True)
    consensus = alignment.cons_seq[0]
    msa_alignment = alignment.msa_seq
    return(consensus, msa_alignment)

def collect_consensus(dup_dict, min_read_count=3):
    du_names = dup_dict.keys()
    dups_consensus = []
    for du in du_names:
        dups_read_count = len(dup_dict[du])
        if dups_read_count < min_read_count:
            continue
        sequences = dup_dict[du]
        consensus_seq, rep_MSA = abpoa_MSA(sequences)
        dups_consensus.append([du, consensus_seq, dups_read_count])
    return(dups_consensus)

def consensus_dfm_to_bam(dups_consensus, output_bam):
    for du, consensus_seq, dups_read_count in dups_consensus:
        read_name = f"{du}_consensus"
        zm_tag = int(du.split("/")[1])
        a = pysam.AlignedSegment()
        a.query_name = read_name
        a.query_sequence = consensus_seq
        a.flag = 4  # unmapped flag
        a.is_unmapped = True
        a.set_tag("du", du)
        a.set_tag("zm", zm_tag)
        a.set_tag("YC", "240,187,201") # Colors reads, useful for visualization
        a.set_tag("dc", dups_read_count) # Duplication count
        output_bam.write(a)

def dedup_bam(unique_fa, dup_fa, output_bam, min_read_count):
    # First create a dfm from the input table to group reads by pbmarkdup du group tags
    dup_dict = extract_dup_groups(unique_fa, dup_fa)
    # Use MSA to get consensus sequences (using default read numbers here)
    dups_consensus = collect_consensus(dup_dict, min_read_count=min_read_count)
    # Create an unaligned bam file from consensus sequences
    consensus_dfm_to_bam(dups_consensus, output_bam)


consensus_top = pbdup_top.replace('.fa','.consensus.bam')
consensus_bot = pbdup_bot.replace('.fa','.consensus.bam')

bam = pysam.AlignmentFile(align_bam, "rb")
output_bam_top = pysam.AlignmentFile(consensus_top, "wb", template=bam, threads=60)
output_bam_bot = pysam.AlignmentFile(consensus_bot, "wb", template=bam, threads=60)
bam.close()

dedup_bam(pbdup_top, dup_top, output_bam_top, 1)
dedup_bam(pbdup_bot, dup_bot, output_bam_bot, 1)

output_bam_top.close()
output_bam_bot.close()

# Realign consensus reads
cons_aln_top = consensus_top.replace('.bam','_aligned.bam')
cons_aln_bot = consensus_bot.replace('.bam','_aligned.bam')
shell_command = f'bash -c "minimap2 -t {ncpu} -I 8G --MD -Y -y -a -x map-pb {ref_fasta} <(samtools fastq -T \'*\' {consensus_top}) | samtools sort > {cons_aln_top}"'
output = subprocess.run(shell_command, shell=True, check=True, capture_output=True, text=True)
output = subprocess.run(f'samtools index {cons_aln_top}', shell=True, check=True, capture_output=True, text=True)
shell_command = f'bash -c "minimap2 -t {ncpu} -I 8G --MD -Y -y -a -x map-pb {ref_fasta} <(samtools fastq -T \'*\' {consensus_bot}) | samtools sort > {cons_aln_bot}"'
output = subprocess.run(shell_command, shell=True, check=True, capture_output=True, text=True)
output = subprocess.run(f'samtools index {cons_aln_bot}', shell=True, check=True, capture_output=True, text=True)


# 6) Identify & quantify variants --------------------------------------------------------------------

region_lists = []
for chrom,coords in regions.items():
    for i in range(len(coords['starts'])):
        region_lists.append([chrom, int(coords['starts'][i]), int(coords['ends'][i])])


# Track allele counts in 1-based coordinates that match IGV. (BED and BAM are 0-based) !!!
# "valid_strands" indicates whether both or only top or bottom can be used for quantification at C->T (or G->A) sites.
top_lookup = {'A':'top_A', 'C':'top_C', 'G':'top_G', 'T':'top_T'}
bottom_lookup = {'A':'bottom_A', 'C':'bottom_C', 'G':'bottom_G', 'T':'bottom_T'}

base_counts = dict()
for rl in region_lists:
    chrom = rl[0]
    # Don't add positions within "min_dist" from the read ends
    for pos in range(rl[1]+1+min_dist, rl[2]+1-min_dist):
        base_counts[f'{chrom}:{pos}'] = {'chrom':chrom, 'position':pos, 'ref_base':None, 'valid_strands':None, 'top_A':0, 'top_C':0, 'top_G':0, 'top_T':0, 'bottom_A':0, 'bottom_C':0, 'bottom_G':0, 'bottom_T':0}

for rl in region_lists:
    chrom = rl[0]
    rStart = rl[1]
    rEnd = rl[2]
    # Top Strand Consensus Reads
    py_cons_aln_top = pysam.AlignmentFile(cons_aln_top, "rb")
    for read in py_cons_aln_top.fetch(chrom, rStart, rEnd):
        if read.is_secondary == False and read.is_supplementary == False:
            if abs(rStart - read.reference_start) <= min_dist*2 and abs(rEnd - read.reference_end) <= min_dist*2:
                seq = read.seq
                pair = read.get_aligned_pairs(matches_only=False, with_seq=True)
                for pos in pair:
                    if pos[0] != None and pos[1] != None: # ignore insertions & deletions
                        mcoord = pos[0]
                        ref_coord = pos[1] + 1
                        ref_base = pos[2].upper()
                        read_base = seq[mcoord]
                        pos_key = f'{chrom}:{ref_coord}'
                        if pos_key in base_counts.keys():
                            base_counts[pos_key]['ref_base'] = ref_base
                            if ref_base == 'C':
                                base_counts[pos_key]['valid_strands'] = 'bottom'
                            elif ref_base == 'G':
                                base_counts[pos_key]['valid_strands'] = 'top'
                            else:
                                base_counts[pos_key]['valid_strands'] = 'both'
                                # base_counts[pos_key][total_lookup[read_base]] += 1
                            base_counts[pos_key][top_lookup[read_base]] += 1
    py_cons_aln_top.close()
    # Bottom Strand Consensus Reads
    py_cons_aln_bottom = pysam.AlignmentFile(cons_aln_bot, "rb")
    for read in py_cons_aln_bottom.fetch(chrom, rStart, rEnd):
        if read.is_secondary == False and read.is_supplementary == False:
            if abs(rStart - read.reference_start) <= min_dist*2 and abs(rEnd - read.reference_end) <= min_dist*2:
                seq = read.seq
                pair = read.get_aligned_pairs(matches_only=False, with_seq=True)
                for pos in pair:
                    if pos[0] != None and pos[1] != None: # ignore insertions & deletions
                        mcoord = pos[0]
                        ref_coord = pos[1] + 1
                        ref_base = pos[2].upper()
                        read_base = seq[mcoord]
                        pos_key = f'{chrom}:{ref_coord}'
                        if pos_key in base_counts.keys():
                            base_counts[pos_key]['ref_base'] = ref_base
                            if ref_base == 'G':
                                base_counts[pos_key]['valid_strands'] = 'top'
                            elif ref_base == 'C':
                                base_counts[pos_key]['valid_strands'] = 'bottom'
                            else:
                                base_counts[pos_key]['valid_strands'] = 'both'
                                # base_counts[pos_key][total_lookup[read_base]] += 1
                            base_counts[pos_key][bottom_lookup[read_base]] += 1
    py_cons_aln_bottom.close()


df = pd.DataFrame.from_dict(base_counts, orient="index")

df.to_csv(f'{out_dir}/{sample_name}_daPCR_baseCounts.tsv', sep='\t', index=False)

