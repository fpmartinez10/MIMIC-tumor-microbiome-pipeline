#!/bin/bash
#SBATCH -t 1:00:00
#SBATCH --mem=20G
#SBATCH --nodes=5
#SBATCH --ntasks-per-node=1
#SBATCH -o unmapped_reads_PMABM000ASJ_PMCRZ938MJJ_no_adapters_post_quality_filter.trimmed.fastq
#SBATCH -e trimmomatic_err.log
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl


# Activate the conda environment
source /hpc/pmc_kester/fperezmartinez/miniconda3/bin/activate kraken_env


# Run Trimmomatic
java -jar miniconda3/envs/kraken_env/share/trimmomatic-0.39-2/trimmomatic.jar \
    SE \
    -phred33 \
    -trimlog fastqc_PMABM000ASJ_PMCRZ938MJJ/trimlog.txt \
    unmapped_reads_PMABM000ASJ_PMCRZ938MJJ.fastq \
    fastqc_PMABM000ASJ_PMCRZ938MJJ/unmapped_reads_PMABM000ASJ_PMCRZ938MJJ.trimmed.fastq \
    ILLUMINACLIP:miniconda3/envs/kraken_env/share/trimmomatic-0.39-2/adapters/TruSeq3-SE.fa:2:30:7 \
    MINLEN:28 \
    --noextract	


# Create directory to store the fastqc output
mkdir -p  unmapped_reads_PMABM000ASJ_PMCRZ938MJJ_trimmed_fastqc_output
 
# Run FastQC with a previous quallity filter
fastq_quality_filter -q 15 -p 50 -i fastqc_PMABM000ASJ_PMCRZ938MJJ/unmapped_reads_PMABM000ASJ_PMCRZ938MJJ.trimmed.fastq | \
fastqc -o unmapped_reads_PMABM000ASJ_PMCRZ938MJJ_trimmed_fastqc_output /dev/stdin

