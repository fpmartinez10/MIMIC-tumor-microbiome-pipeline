#!/bin/bash
#SBATCH --job-name=beta_diversity_combined_bracken
#SBATCH --output=beta_diversity_combined_bracken.py_%j.log
#SBATCH --error=beta_diversity_combined_bracken.py_%j.err
#SBATCH --nodes=4
#SBATCH --mem=20G
#SBATCH --time=4:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl # Email to which notifications will be sent

# Activate the conda environment
source /hpc/pmc_kester/fperezmartinez/miniconda3/bin/activate kraken_env

# Create output directory if it doesn't exist
output_dir="beta_diversity_65_samples"
mkdir -p $output_dir

# Define input file and type
input_file="Species_combined_bracken_output.txt" # Combined Bracken file
file_type="bracken" # Adjust this to match your file type
taxonomy_level="S" # Adjust this to your desired taxonomy level

# Run the Python script
python beta_diversity_combined_bracken_v2.py -i $input_file --type $file_type --level $taxonomy_level > "beta_diversity_65_samples/beta_diversity_${file_type}_${taxonomy_level}_output.txt"

