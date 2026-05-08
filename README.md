# MIMIC Tumor Microbiome Pipeline

Metagenomics and metatranscriptomics analysis pipeline for gut microbiome profiling in pediatric brain tumor patients.

This repository contains **analysis scripts only**. Raw sequencing data is not included and access requires institutional approval from the data custodian (see [Data Availability](#data-availability)).

---

## Study overview

**Cohort**: MIMIC — a Dutch pediatric oncology cohort of children with primary brain tumors (including medulloblastoma, glioblastoma, diffuse midline glioma, low-grade glioma, and ependymoma).

**Aim**: Characterize the gut microbiome of pediatric brain tumor patients using whole-genome sequencing (WGS/DNA) and RNA-seq (metatranscriptomics), and compare microbial community composition across tumor subclasses and treatment timepoints.

**Sample types**: Stool samples collected at multiple timepoints (baseline, day 14, months 3/6/12) per patient.

**Sequencing**: CRAM files (paired-end WGS and RNA-seq).

---

## Pipeline overview

```
CRAM input
    │
    ▼
Map to GRCh38 (human genome) → extract unmapped reads
    │
    ▼
Map to CHM13 (second human reference) → extract unmapped reads
    │
    ▼
Trimmomatic (adapter trimming, quality filtering: min length 50 bp, Phred ≥ 10)
    │
    ▼
Kraken2 (taxonomic classification — Standard DB)
    │
    ▼
Bracken2 (abundance re-estimation at species and genus level)
    │
    ▼
Diversity analysis (alpha: Shannon, Simpson, Berger-Parker, Fisher)
                   (beta: Bray-Curtis dissimilarity)
    │
    ▼
Downstream R analysis (differential abundance, statistical comparisons across tumor subclasses)
```

---

## Tools and versions

| Tool | Purpose |
|------|---------|
| Kraken2 | Taxonomic classification |
| Bracken2 | Abundance re-estimation |
| Snakemake | Workflow management |
| Bowtie2 | Human read removal (GRCh38 + CHM13) |
| Trimmomatic | Adapter trimming and quality filtering |
| samtools | SAM/BAM/CRAM conversion |
| FastQC / MultiQC | Quality control |
| R (ALDEx2, vegan, phyloseq) | Differential abundance and diversity analysis |
| Python 3 | Custom analysis scripts |

**Kraken2 database**: Standard DB — download from [https://benlangmead.github.io/aws-indexes/k2](https://benlangmead.github.io/aws-indexes/k2)

---

## Repository structure

```
MIMIC-tumor-microbiome-pipeline/
├── Main_Scripts/                          ← Start here
│   ├── Snake_pipeline_DNA_Standard_DB/    ← Main WGS Snakemake pipeline
│   │   ├── DNA_snakemake_pipeline_Standard_DB.Snakefile
│   │   ├── config.yaml                    ← Add your sample IDs here
│   │   ├── cluster.yaml                   ← HPC resource config
│   │   └── run_Snake_pipeline_DNA.sh      ← Launch script
│   ├── DNA_bracken_analysis_Genus_FINAL.Rmd   ← R analysis at genus level
│   └── DNA_bracken_analysis_Species_FINAL.Rmd ← R analysis at species level
│
├── Snakemake_pipelines/
│   ├── Snake_pipeline_DNA_Standard_DB/    ← WGS pipeline (Snakemake)
│   └── RNA_PE_Standard_DB_snakemake/      ← RNA-seq paired-end pipeline (Snakemake)
│
├── Kraken2_pipeline/                      ← Individual SBATCH scripts (non-Snakemake)
├── Bracken2_scripts/                      ← Combine and convert Bracken reports
├── Diversity_tools/                       ← Alpha and beta diversity calculations
├── Downstream_analysis_in_R/             ← R scripts for downstream analysis
│   ├── Combined_bracken_report_analysis_in_R/
│   └── Downstream_analysis_in_R_16S_vs_WGS/  ← 16S vs WGS comparison scripts
├── IGV_validation/                        ← Validate Bracken results using IGV
├── Useful_scripts/                        ← Utilities (copy, submit multiple sbatches)
└── my_sbatch/                             ← Individual sbatch scripts for HPC
```

---

## Quick start

### 1. Set up your environment

Install Kraken2, Bracken, Bowtie2, Trimmomatic, Snakemake, and samtools on your HPC.

Download the Kraken2 Standard database:
```bash
wget https://genome-idx.s3.amazonaws.com/kraken/k2_standard_20240112.tar.gz
```

### 2. Add your sample IDs to the config

Edit `Main_Scripts/Snake_pipeline_DNA_Standard_DB/config.yaml` (or the relevant Snakemake pipeline config) and replace the placeholder sample IDs with your own.

### 3. Edit resource settings for your HPC

Adjust memory, CPU, and time limits in `cluster.yaml` to match your cluster configuration.

### 4. Run the WGS pipeline

```bash
cd Main_Scripts/Snake_pipeline_DNA_Standard_DB/
sbatch run_Snake_pipeline_DNA.sh
```

This runs the full pipeline: CRAM → human removal → trimming → Kraken2 → Bracken2.

### 5. Combine Bracken reports

```bash
cd Bracken2_scripts/
bash run_combine_bracken_outputs.sh
```

### 6. Downstream analysis in R

Open `Main_Scripts/DNA_bracken_analysis_Genus_FINAL.Rmd` or `DNA_bracken_analysis_Species_FINAL.Rmd` in RStudio. These scripts expect the combined Bracken output and a metadata file (not included) as input.

---

## Data availability

Raw sequencing data (CRAM files) are **not included** in this repository. Access to the MIMIC cohort data requires institutional approval from the original data custodian.

This repository provides the analysis code to reproduce the computational steps of the study. To use these scripts on your own data, replace the sample IDs in the config files with your own.

---

## Running on multiple samples (HPC workflow)

1. Modify the appropriate sbatch script (e.g., `Kraken2_pipeline/RNA_pair_pipeline_kraken2_sbatch_v5.sh`).
2. Use `Useful_scripts/copy_sbatch_scripts.sh` to generate per-sample copies.
3. Submit all jobs at once with `Useful_scripts/submit_all_sbatch.sh`.
4. Collect Bracken reports into one directory with `Bracken2_scripts/copy_braken_reports_into_directory.sh`.
5. Combine all reports with `Bracken2_scripts/run_combine_bracken_outputs.sh`.

---

## Validation with IGV

`IGV_validation/` contains scripts to validate Bracken results by mapping reads back to reference genomes of the top-ranked bacteria and visualising coverage:

1. `download_reference_genomes_v3.py` — download NCBI reference genomes for your species of interest.
2. `validation_bracken_output_v3.py` — map reads to reference genomes.
3. `plot_coverage_v7.py` — plot coverage across all samples for a given reference genome.

---

## Citation

If you use these scripts in your research, please cite this repository:

> Perez Martinez, F. (2024). *MIMIC Tumor Microbiome Pipeline: Metagenomics and metatranscriptomics analysis pipeline for gut microbiome profiling in pediatric brain tumor patients*. GitHub. https://github.com/fpmartinez10/MIMIC-tumor-microbiome-pipeline

Please also cite the underlying tools: **Kraken2**, **Bracken2**, and **KrakenTools** (Wood et al., 2019; Lu et al., 2022).

---

## Support and contributions

If you find these scripts useful, please consider **starring the repository** ⭐ — it helps others discover the pipeline and supports open science in pediatric oncology research.

Found a bug or have a suggestion? Open an [issue](https://github.com/fpmartinez10/MIMIC-tumor-microbiome-pipeline/issues) or submit a pull request.
