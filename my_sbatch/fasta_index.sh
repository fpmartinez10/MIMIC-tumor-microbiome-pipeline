#!/bin/bash
#SBATCH -t 16:20:00
#SBATCH --mem=30G
#SBATCH --nodes=30
#SBATCH -o fasta_index.log
#SBATCH -e fasta_index.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl #Email to which notifications will be sent

# Activate the conda environment
source /hpc/pmc_kester/fperezmartinez/miniconda3/bin/activate kraken_env

# Create FASTA index of the UHGG catalog reference genome to use both as reference for Pathseq
samtools faidx merged_genomes.fa

