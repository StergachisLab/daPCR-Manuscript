import csv
import re


humanized_dup_groups = 'htt_group_repeat_lengths_Humanized.tsv'
humanized_consensus_reads = 'htt_repeat_counts_Consensus_Humanized.tsv'


cons_da = []
with open(humanized_consensus_reads) as fr:
    reader = csv.DictReader(fr, delimiter="\t")
    for line in reader:
        # Remove CAA repeat at the end of the repeat seq
        trimmed_seq = line['repeat_seq'][:-6] + line['repeat_seq'][-3:]
        if line['strand'] == 'top':
            nWT = len(re.findall("CAG", trimmed_seq))
            WT_indices = [m.start() for m in re.finditer("CAG", trimmed_seq)]
            nDA = len(re.findall("TAG", trimmed_seq))
            DA_indices = [m.start() for m in re.finditer("TAG", trimmed_seq)]
            # check for indels
            indel = False
            if (1 in [n%3 for n in WT_indices] or 2 in [n%3 for n in WT_indices]) or (1 in [n%3 for n in DA_indices] or 2 in [n%3 for n in DA_indices]):
                indel = True
            cons_da.append({'zmw':line['zmw'], 'sample':line['sample'], 'strand':line['strand'], 'nWT_repeats':nWT, 'nDA_repeats':nDA, 'indel':indel})
        elif line['strand'] == 'bottom':
            nWT = len(re.findall("CAG", trimmed_seq))
            WT_indices = [m.start() for m in re.finditer("CAG", trimmed_seq)]
            nDA = len(re.findall("CAA", trimmed_seq))
            DA_indices = [m.start() for m in re.finditer("TAG", trimmed_seq)]
            # check for indels
            indel = False
            if (1 in [n%3 for n in WT_indices] or 2 in [n%3 for n in WT_indices]) or (1 in [n%3 for n in DA_indices] or 2 in [n%3 for n in DA_indices]):
                indel = True
            cons_da.append({'zmw':line['zmw'], 'sample':line['sample'], 'strand':line['strand'], 'nWT_repeats':nWT, 'nDA_repeats':nDA, 'indel':indel})


y = 0
n = 0
for cs in cons_da:
    if cs['nDA_repeats'] > 0:
        print(cs)
        y += 1
    else:
        n += 1


with open("htt_repeat_deamination_counts.tsv", "w", newline="") as csvfile:
    writer = csv.DictWriter(csvfile, fieldnames=cons_da[0].keys(), delimiter="\t")
    writer.writeheader()
    writer.writerows(cons_da)

