#!/bin/bash
#SBATCH --job-name=coverage_plot
#SBATCH --output=coverage_plot_%j.log
#SBATCH --error=coverage_plot_%j.err
#SBATCH --nodes=10
#SBATCH --mem=40G
#SBATCH --time=1:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl #Email to which notifications will be sent

# Activate the conda environment
source /hpc/pmc_kester/fperezmartinez/miniconda3/bin/activate kraken_env

# Run the Python script
python validation/plot_coverage_v7.py
