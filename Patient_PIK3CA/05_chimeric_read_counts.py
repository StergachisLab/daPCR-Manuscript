import pysam
import csv
import pandas as pd


sample_names = ['PIK3CA_2_v2106042_chimera_PS01782_2003','PS01338_1_1908108','PS01339_2_v2106042','PS01340_3_v2108014','PS01341_4_v2108017','PS01342_5_v2108023','PS01343_6_v2202004','PS01344_7_v2205008','PS01345_8_v2206008-P','PS01346_9_v2408026']
bams = [f'data/{SN}/{SN}_daPCR.hg38.fa_aligned.bam' for SN in sample_names]

target_BED = 'PIK3CA_regions.bed'

min_da = 5
min_dist = 30
cutoff = 0.8 # proportion of CT or GA cutoff for identifying the read strand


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

# Only count Exon 9
num_regions = 1

sample_counts = []

for i in range(len(sample_names)):
    align_bam = bams[i]
    strand_counts = {'sample':sample_names[i],'total':0,'on_target':0,'stranded':0,'stranded_minDA':0,'none':0,'undetermined':0}
    bam = pysam.AlignmentFile(align_bam, "rb")
    for read in bam:
        if read.is_secondary == False and read.is_supplementary == False:
            # confirm read is within one of the target regions and full length
            on_target = False
            chrom = read.reference_name
            if chrom in regions.keys():
                for i in range(num_regions):
                    if abs(regions[chrom]['starts'][i] - read.reference_start) <= min_dist:
                        if abs(regions[chrom]['ends'][i] - read.reference_end) <= min_dist:
                            on_target = True
                            break
            strand_counts['total'] += 1
            if on_target:
                strand_counts['on_target'] += 1
                strand,n_da = determine_da_strand_MD(read, cutoff)
                MD = read.get_tag('MD')
                # write raw read to new BAM by strand
                if strand == 'CT':
                    strand_counts['stranded'] += 1
                    if n_da >= min_da:
                        strand_counts['stranded_minDA'] += 1
                elif strand == 'GA':
                    strand_counts['stranded'] += 1
                    if n_da >= min_da:
                        strand_counts['stranded_minDA'] += 1
                elif strand == 'none':
                    strand_counts['none'] += 1
                elif strand == 'undetermined':
                    strand_counts['undetermined'] += 1
    bam.close()
    sample_counts.append(strand_counts)

df = pd.DataFrame(sample_counts)

df.to_csv('chimera_counts.csv', index=False)
