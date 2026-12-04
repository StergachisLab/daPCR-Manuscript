from glob import glob
import os
import pandas as pd


top_dups = sorted(glob('data/*/Ex*_pbdup_TOP.fa'))
bottom_dups = sorted(glob('data/*/Ex*_pbdup_BOTTOM.fa'))

out_rows = []
for i in range(len(top_dups)):
    region = os.path.basename(top_dups[i]).split('_')[0]
    mix = os.path.basename(top_dups[i]).split('_')[1]
    with open(top_dups[i]) as fr:
        for line in fr:
            if line.startswith('>'):
                header = line.strip()
                n_dup = header.split(' ')
                if len(n_dup) == 1:
                    out_rows.append([region, mix, 'top', 1])
                else:
                    out_rows.append([region, mix, 'top', int(n_dup[1].lstrip('ds:i:'))])
    with open(bottom_dups[i]) as fr:
        for line in fr:
            if line.startswith('>'):
                header = line.strip()
                n_dup = header.split(' ')
                if len(n_dup) == 1:
                    out_rows.append([region, mix, 'bottom', 1])
                else:
                    out_rows.append([region, mix, 'bottom', int(n_dup[1].lstrip('ds:i:'))])

df = pd.DataFrame(out_rows, columns=['Region','Mix','Strand','Duplicates'])
df.to_csv('duplicate_read_counts.csv', index=False)

