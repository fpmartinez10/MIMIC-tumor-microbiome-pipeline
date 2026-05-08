#!/bin/bash
#SBATCH -t 16:15:00
#SBATCH --mem=30G
#SBATCH --nodes=30
#SBATCH -o dict_pathseq.log
#SBATCH -e dict_pathseq.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl #Email to which notifications will be sent

# Activate the conda environment
source /hpc/pmc_kester/fperezmartinez/miniconda3/bin/activate pathseq_env

# Create patseq dictionary from the reference merged UHGG species genomes
gatk CreateSequenceDictionary \
    -R merged_genomes.fa \
    -O merged_genomes.dict

