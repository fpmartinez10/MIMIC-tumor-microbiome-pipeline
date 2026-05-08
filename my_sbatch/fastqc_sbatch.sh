#!/bin/bash
#SBATCH -t 5:05:00
#SBATCH --mem=20G
#SBATCH --nodes=20
#SBATCH --ntasks-per-node=4
#SBATCH -o log_fastqc.out
#SBATCH -e errlog_fastqc.out
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl #Email to which notifications will be sent

# Activate the conda environment
source /hpc/pmc_kester/fperezmartinez/miniconda3/bin/activate kraken_env

# Run the samtools command
#samtools --version

# Create the output directory if it doesn't exist
mkdir -p fastqc_unmapped_reads_PMABM000ASJ_PMCRZ938MJJ_CHM13_output

# Run FastQC with a previous quallity filter
fastq_quality_filter -q 15 -p 50 -i unmapped_reads_PMABM000ASJ_PMCRZ938MJJ.fastq | \
fastqc -o fastqc_unmapped_reads_PMABM000ASJ_PMCRZ938MJJ_CHM13_output /dev/stdin




# Run FastQC on the output of Bowtie2
#samtools fastq -F 4 -N -s bowtie2_unmapped_reads_PMABM000ASJ_PMCRZ938MJJ_CHM13.sam | \
 # fastq_quality_filter -q 15 -p 50 - | \
  #fastqc -o fastqc_unmapped_reads_PMABM000ASJ_PMCRZ938MJJ_CHM13_output

# Convert SAM to FASTQ
#samtools fastq -F 4 -N -s bowtie2_unmapped_reads_PMABM000ASJ_PMCRZ938MJJ_CHM13.sam > unmapped_post_CHM13.fastq

# Quality Filtering
#fastq_quality_filter -q 15 -p 50 -i unmapped_post_CHM13.fastq -o filtered_unmapped_post_CHM13.fastq

# Adapter Trimming (example using cutadapt)
#cutadapt -a ADAPTER_SEQUENCE -o trimmed_unmapped_post_CHM13.fastq filtered_unmapped_post_CHM13.fastq

# Run FastQC
#fastqc filtered_unmapped_post_CHM13.fastq #trimmed_unmapped_post_CHM13.fastq 




