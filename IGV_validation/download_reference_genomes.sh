#!/bin/bash
#SBATCH --job-name=download_reference_genomes
#SBATCH --output=download_reference_genomes_%j.log
#SBATCH --error=download_reference_genomes_%j.err
#SBATCH --nodes=1
#SBATCH --mem=30G
#SBATCH --time=14:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl #Email to which notifications will be sent

# Activate the conda environment
source /hpc/pmc_kester/fperezmartinez/miniconda3/bin/activate kraken_env

# Run the Python script
python MIMIC_omics/IGV_validation/download_reference_genomes_v3.py

