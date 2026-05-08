#!/bin/bash
#SBATCH --job-name=DNA_validation_bracken_output
#SBATCH --output=DNA_validation_bracken_output.log
#SBATCH --error=DNA_validation_bracken_output.err
#SBATCH --nodes=12
#SBATCH --mem=30G
#SBATCH --time=48:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl #Email to which notifications will be sent

# Activate the conda environment
source /hpc/pmc_kester/fperezmartinez/miniconda3/bin/activate kraken_env

# Run the Python script
python MIMIC_omics/IGV_validation/validation_DNA_bracken_output.py


