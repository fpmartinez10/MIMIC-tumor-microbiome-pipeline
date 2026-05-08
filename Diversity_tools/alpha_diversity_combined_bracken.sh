#!/bin/bash
#SBATCH --job-name=alpha_diversity_combined_bracken
#SBATCH --output=alpha_diversity_combined_bracken.py_%j.log
#SBATCH --error=alpha_diversity_combined_bracken.py_%j.err
#SBATCH --nodes=4
#SBATCH --mem=20G
#SBATCH --time=4:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl #Email to which notifications will be sent

# Activate the conda environment
source /hpc/pmc_kester/fperezmartinez/miniconda3/bin/activate kraken_env

# Create output directory if it doesn't exist
mkdir -p alpha_diversity_65_samples

# Define alpha diversity types
alpha_types=("Sh" "BP" "Si" "ISi" "F")

# Loop over alpha diversity types
for alpha_type in "${alpha_types[@]}"; do
    # Run the Python script for each alpha type
    python alpha_diversity_combined_bracken.py -f Species_combined_bracken_output.txt \
	-a $alpha_type > alpha_diversity_65_samples/alpha_diversity_${alpha_type}_output.txt
done

