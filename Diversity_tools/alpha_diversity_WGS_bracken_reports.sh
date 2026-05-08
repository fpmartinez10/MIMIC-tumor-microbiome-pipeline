#!/bin/bash
#SBATCH --job-name=alpha_diversity_combined_bracken
#SBATCH --output=alpha_diversity_combined_bracken.py_%j.log
#SBATCH --error=alpha_diversity_combined_bracken.py_%j.err
#SBATCH --nodes=1
#SBATCH --mem=20G
#SBATCH --time=4:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl # Email to which notifications will be sent

# Activate the conda environment
source /hpc/pmc_kester/fperezmartinez/miniconda3/bin/activate kraken_env

# Define alpha diversity types
alpha_types=("Sh" "BP" "Si" "ISi" "F")

# Output file where all results will be saved
output_file="combined_alpha_diversity_26_WGS_output.txt"

# Add header to output file
echo -e "Sample\tShannon\tBerger-Parker\tSimpson\tInverse_Simpson\tFisher" > $output_file

# Get list of sample names from the specified directory path
sample_names=$(ls ../DNA_Kraken_Standard_DB/*_DNA_Standard_DB/*__StandardDB_bracken_restrictive_trimmed_report.txt | \
    sed 's|../DNA_Kraken_Standard_DB/\(.*\)_DNA_Standard_DB/.*|\1|' | sort | uniq)

# Loop over sample names
for sample in $sample_names; do
    # Start a line for this sample with the sample name
    output_line="$sample"
    
    # Loop over alpha diversity types and calculate each
    for alpha_type in "${alpha_types[@]}"; do
        # Run the Python script for each sample and alpha type and capture the output
        result=$(python alpha_diversity_WGS_bracken_reports.py -s $sample -a $alpha_type)
        
        # Extract the numeric result (assuming the Python script prints it in a consistent format)
        alpha_value=$(echo $result | grep -oP '\d+\.\d+')

        # Append the result for this alpha diversity type to the output line
        output_line="$output_line\t$alpha_value"
    done
    
    # Append the full line to the output file
    echo -e $output_line >> $output_file
done

