#!/bin/bash
#SBATCH --job-name=validation_bracken_output_v2
#SBATCH --output=validation_bracken_output_v2.py_%j.log
#SBATCH --error=validation_bracken_output_v2.py_%j.err
#SBATCH --nodes=24
#SBATCH --mem=24G
#SBATCH --time=48:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl #Email to which notifications will be sent

# Activate the conda environment
source /hpc/pmc_kester/fperezmartinez/miniconda3/bin/activate kraken_env

# Run the Python script
python validation_bracken_output_v3.py


