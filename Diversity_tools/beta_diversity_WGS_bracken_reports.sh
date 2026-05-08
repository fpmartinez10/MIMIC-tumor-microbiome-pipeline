#!/bin/bash
#SBATCH --job-name=bray_curtis_dissimilarity
#SBATCH --output=bray_curtis_dissimilarity_%j.log
#SBATCH --error=bray_curtis_dissimilarity_%j.err
#SBATCH --nodes=1
#SBATCH --mem=20G
#SBATCH --time=4:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl # Email to which notifications will be sent

# Activate the conda environment
source /hpc/pmc_kester/fperezmartinez/miniconda3/bin/activate kraken_env

# Get list of sample names and paths to Bracken reports
input_files=$(ls ../DNA_Kraken_Standard_DB/*_DNA_Standard_DB/*__StandardDB_bracken_restrictive_trimmed_report.txt) taxonomy_level="S" # Specify 
taxonomy_level= "S" # S for species and G for genus)

# Run the Python script
python beta_diversity_WGS_bracken_reports.py \
    -i $input_files \
    --type bracken \
    --level $taxonomy_level > "bray_curtis_Species_matrix_output.txt"

