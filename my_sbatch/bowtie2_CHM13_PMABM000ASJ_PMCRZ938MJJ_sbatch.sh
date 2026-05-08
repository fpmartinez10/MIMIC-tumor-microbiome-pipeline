#!/bin/bash
#SBATCH -t 16:00:00
#SBATCH --mem=30G
#SBATCH --nodes=30
#SBATCH --ntasks-per-node=2
#SBATCH -o log.out
#SBATCH -e errlog.out
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl #Email to which notifications will be sent

# Convert BAM to FASTQ
samtools fastq PMABM000ASJ_PMCRZ938MJJ_RNA-Seq.bam > reads.fastq

# Run Bowtie2
bowtie2 -x references/chm13v2.0 -U reads.fastq -S bowtie2_PMABM000ASJ_PMCRZ938MJJ_RNA-Seq.sam

