import subprocess


htt_barcodes = [2004,2005,2006,2007]
samp_names = ['HTT_m2Stri','HTT_m3Stri','HTT_m11Stri','HTT_m12Stri']
ps_numbers = ['PS01783','PS01784','PS01785','PS01786']

raw_bams = []
for bc in htt_barcodes:
    raw_bams.append(f'data/hifi_reads/m21034_260528_221149.hifi_reads.bc{bc}.bam')

# ALIGN TO hg38
REF_FASTA="mm10.q111.fa"

# end-length 1,000 bp & min 8 da

nCPU = 64

for i in range(len(raw_bams)):
    bam = raw_bams[i]
    ps_num = ps_numbers[i]
    sname = f'{samp_names[i]}_{ps_num}_{htt_barcodes[i]}'
    batch_script = f'{sname}.slurm'
    with open(batch_script,'w') as fw:
        fw.write('#!/bin/bash\n\n')
        fw.write(f'#SBATCH --job-name=daPCR_{sname}\n')
        fw.write('#SBATCH --account=stergachislab\n')
        fw.write('#SBATCH --partition=cpu-g2\n')
        fw.write('#SBATCH --nodes=1\n')
        fw.write(f'#SBATCH --ntasks-per-node={nCPU}\n')
        fw.write('#SBATCH --mem=400G\n')
        fw.write('#SBATCH --time=5-0:00:00\n\n')
        fw.write('#SBATCH --export=all\n')
        fw.write(f'#SBATCH --output={sname}_STDOUT.txt\n')
        fw.write(f'#SBATCH --error={sname}_STDERR.txt\n\n')
        fw.write('# Your programs to run.\n')
        fw.write(f"python python_pipeline_v3_HTT_2k.py -b {bam} -t HTT_mouse_striatum_humanized_mm10_region.bed -n {sname} -o data/{sname} -r {REF_FASTA} -i 99.8 -c {nCPU} -m 8 -d 30")
    subprocess.run(f'sbatch {batch_script}', shell=True, check=False, capture_output=False, text=True)
