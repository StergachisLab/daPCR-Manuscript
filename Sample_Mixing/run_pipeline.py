import csv
from glob import glob
import os
import subprocess


bc_dict = dict()

with open('expt2_REPEAT_bc_manifest.csv') as fr:
    reader = csv.reader(fr)
    for row in reader:
        bc_dict['bc'+row[2]] = f'{row[1]}_{row[0]}_bc{row[2]}'

raw_bams = []
for bc in bc_dict.keys():
    f = glob(f'data/hifi_reads/*{bc}.bam')
    raw_bams.append(os.path.abspath(f[0]))


# ALIGN TO hg38
hgFASTA="hg38.fa"

for bam in raw_bams:
    bc = os.path.basename(bam).split('.')[-2]
    sname = bc_dict[bc]
    if sname.startswith('Ex'):
        batch_script = f'{sname}.slurm'
        with open(batch_script,'w') as fw:
            fw.write('#!/bin/bash\n\n')
            fw.write(f'#SBATCH --job-name=daPCR_{sname}\n')
            fw.write('#SBATCH --account=stergachislab\n')
            fw.write('#SBATCH --partition=cpu-g2\n')
            fw.write('#SBATCH --nodes=1\n')
            fw.write('#SBATCH --ntasks-per-node=1\n')
            fw.write('#SBATCH --mem=2G\n')
            fw.write('#SBATCH --time=15-23:00:00 # Max runtime in DD-HH:MM:SS format.\n\n')
            fw.write('#SBATCH --export=all\n')
            fw.write(f'#SBATCH --output={sname}_STDOUT.txt\n')
            fw.write(f'#SBATCH --error={sname}_STDERR.txt\n\n')
            fw.write(f"python python_pipeline_v3.py -b {bam} -t PIK3CA_regions.bed -n {sname} -o data/{sname} -r {hgFASTA} -i 99.8 -c 96 -m 12 -d 30")
        subprocess.run(f'sbatch {batch_script}', shell=True, check=False, capture_output=False, text=True)

