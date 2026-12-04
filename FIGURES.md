# Figure scripts

Scripts that generate the data panels listed below. Folders match the
experiment folders in this repository; upstream processing for the
Sample_Mixing, Patient_PIK3CA, Htt and Polymerase_Test experiments is in those
folders' numbered scripts.

Every script takes its input directory and an output directory as arguments
(defaults: current directory for inputs, `figures/` for outputs). Each script's
header lists its inputs and usage.

## Figure index

| Panel | Script | Inputs |
|---|---|---|
| 1b (left, right) | `Deamination/fig1b_singleuse_deamination_violins.R` | DAF-QC-SMK results for the 15 single-use DddA replicates, after `run_bam_comparison.sh` |
| 2b | `Htt/fig2b_figS5_repeat_length_consensus_vs_raw.R` | Htt (expt6) repeat-length tables |
| S1a | `Deamination/figS1_deamination_by_sample.R` | DAF-QC-SMK results, DddI inhibitor test |
| S1b | `Deamination/figS1_deamination_by_sample.R` | DAF-QC-SMK results, DddI inhibitor test |
| S1c | `Deamination/figS1c_condition_batch_deamination_boxplot.R` | DAF-QC-SMK results, condition batch test, after `run_bam_comparison.sh` |
| S1d | `Deamination/figS1_deamination_by_sample.R` | DAF-QC-SMK results, DddA water titration |
| S2b (left) | `Sample_Mixing/figS2b_read_count_lineplot.R` | `read_count_stats.tsv` |
| S2b (right), S2c | `Sample_Mixing/figS2bc_duplicate_share_and_locus_summary.py` | `read_count_stats.tsv`, `duplicate_read_counts.csv`, `titration_all_positions_top2_variants*.tsv` |
| S3a | `Patient_PIK3CA/perfect_consensus_support.py` then `Patient_PIK3CA/figS3a_ranked_perfect_support.py` | PS01338 consensus/raw BAMs and duplicate FASTAs; minDup2 and minDup3 variant calls |
| S3b | `Patient_PIK3CA/figS3b_depth_vs_vaf_theory.py` | `expt3_PIK3CA_patient_results.csv`, `consensus_median_counts_by_region.tsv` |
| S4 | `Htt/figS4_deviation_sd_by_nDA.R` | Htt (expt6) repeat-length and deamination tables |
| S5a–e | `Htt/fig2b_figS5_repeat_length_consensus_vs_raw.R` | Htt (expt6) repeat-length tables |
| Text: % of consensus groups with a raw read differing in length; maximum within-group range | `Htt/fig2b_figS5_repeat_length_consensus_vs_raw.R` → `tables/minDup3_repeat_discordance_summary.tsv` (per group: `minDup3_group_repeat_discordance.tsv`) | Htt (expt6) repeat-length tables |
| S6b, S6c | `Polymerase_Test/figS6bc_polymerase_repeat_lengths.R` | Polymerase_Test (expt5) repeat-length tables |

## Deamination (Figure 1b, Supplementary Figure 1)

Reads were processed with [DAF-QC-SMK](https://github.com/StergachisLab/DAF-QC-SMK)
(ONT, FASTQ input, hg38 analysis set). Parameters differing between runs:

| Experiment | Panels | DAF-QC-SMK commit | chimera_cutoff | min_deamination_count | end_tolerance |
|---|---|---|---|---|---|
| Single-use DddA replicates (1, 1.6, 2 nM; 5 each) | 1b | `dda0c31` | 0.2 | 10 | 100 |
| DddI inhibitor test | S1a, S1b | `83ab292` | 0.2 | 10 | 100 |
| Condition batch test | S1c | `dda0c31` | 0.9 | 50 | 30 |
| DddA water titration | S1d | `dda0c31` | 0.2 | 10 | 100 |

All runs used `consensus_min_reads: 3`, `dup_min_id_perc: 99.2`.

Figure 1b and S1c use a threshold-free per-read rate recomputed from the BAMs:

```bash
# for each DAF-QC-SMK results directory
Deamination/run_bam_comparison.sh results SingleUse_1.6nM_r1_v2.3 SingleUse_1.6nM_r2_v2.3 ...
```

`fig1b_singleuse_deamination_violins.R` expects all 15 replicate folders
(`SingleUse_{1nM,1.6nM,2nM}_r{1..5}_v2.3`) under one results directory.

`figS1_deamination_by_sample.R` is run once per experiment, on that run's
`results/` directory; it writes both `deamination_rate_by_sample_inclusive.pdf`
and `full_length_fraction_by_sample.pdf`.

## Patient_PIK3CA (Supplementary Figure 3)

S3a uses variant calls made with a minimum of 2 reads per duplicate group.
These come from `01_quantify_patient_basecalls.py` and
`02_identify_putative_variants.py` with `min_dups = 2` in `01_...`, and `02_...`
reading `patient_PIK3CA_top2_basecalls_minDup-2.tsv` and writing
`all_patient_calls_minDup-2.csv`. Then:

```bash
python Patient_PIK3CA/perfect_consensus_support.py \
    --data-dir data/PS01338_1_1908108 --sample PS01338_1_1908108 \
    --calls all_patient_calls_minDup-2.csv --regions-bed PIK3CA_regions.bed \
    --output PS01338_minDup2_perfect_consensus_summary.tsv
python Patient_PIK3CA/figS3a_ranked_perfect_support.py \
    --summary PS01338_minDup2_perfect_consensus_summary.tsv \
    --mindup3-calls all_patient_calls.csv --sample PS01338_1_1908108
```

## Software

Figures were regenerated with these versions:

- R 4.5.3, tidyverse 2.0.0 (ggplot2 4.0.2, readr 2.2.0, dplyr 1.2.0, tidyr 1.3.2, purrr 1.2.1, stringr 1.6.0), ggpubr 1.0.0
- Python 3.11 with pandas 3.0.3, matplotlib 3.11.1 (S2b right, S2c, S3a)
- Python 3.9 with pandas 2.1.4, numpy 1.26.4, matplotlib 3.8.4 (S3b)
- Python 3.12 with pysam 0.23.0, samtools 1.21 (`bam_deamination_comparison.py`, `perfect_consensus_support.py`)
