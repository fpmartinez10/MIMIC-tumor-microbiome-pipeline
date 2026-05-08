#!/bin/bash
#SBATCH -t 3:00:00
#SBATCH --mem=30G
#SBATCH --nodes=30
#SBATCH --ntasks-per-node=4
#SBATCH -o log.out
#SBATCH -e errlog.out
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl #Email to which notifications will be sent

# Activate the conda environment
source /hpc/pmc_kester/fperezmartinez/miniconda3/bin/activate kraken_env

#  Extract the unmapped reads from the BAM file
#samtools fastq -f 4 PMABM000ASJ_PMCRZ938MJJ_RNA-Seq.bam > unmapped_reads_PMABM000ASJ_PMCRZ938MJJ.fastq

# Run Bowtie2
bowtie2 -x references/chm13v2.0 -U unmapped_reads_PMABM000ASJ_PMCRZ938MJJ.fastq -S bowtie2_unmapped_reads_PMABM000ASJ_PMCRZ938MJJ_CHM13.sam

#bowtie2 -x references/chm13v2.0 -U PMABM000ASJ_PMCRZ938MJJ_RNA-Seq.bam -S bowtie2_unmapped_reads_PMABM000ASJ_PMCRZ938MJJ_CHM13.sam

