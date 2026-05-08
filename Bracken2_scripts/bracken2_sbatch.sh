#!/bin/bash
#SBATCH -t 18:15:00
#SBATCH --mem=30G
#SBATCH --nodes=15  # adjust threads in the script according to the number of nodes
#SBATCH -o bracken2.log
#SBATCH -e bracken2.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl #Email to which notifications will be sent

# Activate Bracken environment
source /hpc/pmc_kester/fperezmartinez/miniconda3/bin/activate bracken_env

# Define the CRAM sample name variable
cram_sample_name="PMLBM000BIF_PMCRZ214LPN"

# Define the input directory
input_dir="Species_level_kraken_pipeline_samples_outputs/${cram_sample_name}_analysis"

# Create a directory to store the analysis outputs
output_dir="Braken_Genus_level_reports"
mkdir -p "$output_dir"

# Define output braken file name
output_braken_file="${output_dir}/${cram_sample_name}_genus_level_bracken_report.txt"
# BEFORE RUNNING: REMEMBER to manually change the Braken taxonomy level (S for Species, G for Genus...)


# Build database for Bracken
bracken-build -d /hpc/pmc_kester/fperezmartinez/kraken2_db_uhgg_v2 -t 15 -k 35

# Run Bracken
bracken -d /hpc/pmc_kester/fperezmartinez/kraken2_db_uhgg_v2 -i "${input_dir}/${cram_sample_name}_kraken_report.txt" \
 -o "${output_braken_file}" -l G

# Deactivate Conda environment
#source /hpc/pmc_kester/fperezmartinez/miniconda3/bin/deactivate bracken_env
conda deactivate



