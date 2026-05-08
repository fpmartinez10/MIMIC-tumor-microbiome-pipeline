#!/bin/bash

#SBATCH -t 10:15:00
#SBATCH --mem=30G
#SBATCH --nodes=30
#SBATCH --job-name=bam_conversion
#SBATCH --output=bam_conversion.out
#SBATCH --error=bam_conversion.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl #Email to which notifications will be sent


# Script to convert fastq files (obtained after quality filterring and trimming)to bam files. These bam files will be then
# used as input for Pathseq.

# Activate the conda environment
source /hpc/pmc_kester/fperezmartinez/miniconda3/bin/activate kraken_env

# Define the CRAM sample name variable
cram_sample_name="PMABM000ASJ_PMCRZ938MJJ"

# Create a directory to store the analysis outputs
input_dir="PMABM000ASJ_PMCRZ938MJJ_kraken2_samples_analysis/5M_fastqc_PMABM000ASJ_PMCRZ938MJJ/"                        #"${cram_sample_name}_analysis"
mkdir -p "$input_dir"

# Step 1: Align FASTQ reads to reference genome using Bowtie2 (i.e, "${input_dir}/CHM13_unmapped_reads_${cram_sample_name}.trimmed.fastq")
bowtie2 -x references/chm13v2.0 -U "${input_dir}/5M_unmapped_reads_${cram_sample_name}_CHM13.trimmed.fastq" -S "${cram_sample_name}_trimmed_output.sam" 

# Step 2: Convert SAM to BAM
samtools view -bS "${cram_sample_name}_trimmed_output.sam" > "${cram_sample_name}_trimmed_output.bam" 

# Step 3: Sort BAM file
samtools sort "${cram_sample_name}_trimmed_output.bam" -o "${cram_sample_name}_sorted_trimmed_output.bam" 

# Step 4: Index sorted BAM file
samtools index "${cram_sample_name}_sorted_trimmed_output.bam"

# Clean up intermediate files (optional)
#rm "${cram_sample_name}_trimmed_output.sam" "${cram_sample_name}_trimmed_output.bam" 

