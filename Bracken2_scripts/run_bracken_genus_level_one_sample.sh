#!/bin/bash
#SBATCH -t 2:00:00  # Job run time
#SBATCH --mem=30G     # Memory allocation
#SBATCH --nodes=1     # Number of nodes
#SBATCH --ntasks=4    # Number of tasks
#SBATCH -o bracken_genus_taxo.log   # Standard output log
#SBATCH -e bracken_genus_taxo.err   # Standard error log
#SBATCH --mail-type=BEGIN,END,FAIL     # Email notifications
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl  # Email address for notifications

# Activate Bracken environment
source /hpc/pmc_kester/fperezmartinez/miniconda3/bin/activate bracken_env

# Define sample to get the taxonomy level bracken
sample_name="PMLBM000KZJ_PMCRZ252ZYT"

# Define taxonomy level
bracken_taxonomy_level="G"  # G for Genus, S for Species
bracken_taxonomy_name="Genus"

# Directory containing Kraken reports
top_level_dir="PMLBM000KZJ_PMCRZ252ZYT_DNA_analysis_pair"

# Directory to save Bracken output files
output_dir="PMLBM000KZJ_PMCRZ252ZYT_bracken_DNA_pair_${bracken_taxonomy_name}"
# Create output directory if it does not exist
mkdir -p "$output_dir"

# Path to Kraken report
kraken_report="${top_level_dir}/${sample_name}_kraken_report.txt"
echo "$kraken_report"

# Build database for Bracken if necessary (skip if already built)
bracken_db_dir="/hpc/pmc_kester/fperezmartinez/kraken2_db_uhgg_v2"
if [ ! -d "$bracken_db_dir" ]; then
    echo "Building Bracken database..."
    bracken-build -d "$bracken_db_dir" -t 30 -k 35
fi

# Iterate over each analysis directory
for analysis_dir in "${top_level_dir}"/*; do
    echo "$analysis_dir"
    if [ "$analysis_dir" == "$kraken_report" ]; then
        echo "Processing directory: $analysis_dir"
        
        # Output Bracken report filename
        output_bracken_file="${output_dir}/${sample_name}_DNA_pair_bracken_${bracken_taxonomy_level}_report.txt"
        echo "Output Bracken report path: $output_bracken_file"

        # Run Bracken if the output file does not exist
        if [ ! -f "$output_bracken_file" ]; then
            if [ ! -f "$kraken_report" ]; then
                echo "ERROR: Input file $kraken_report does not exist"
                continue
            fi
            echo "Running Bracken for $sample_name..."
            bracken -d "$bracken_db_dir" -i "$kraken_report" -o "$output_bracken_file" -l "$bracken_taxonomy_level"
        else
            echo "Bracken report already exists for $sample_name."
        fi
    fi
done

# Deactivate Bracken environment
conda deactivate

echo "Bracken reports successfully created at genus level in directory: $output_dir."

