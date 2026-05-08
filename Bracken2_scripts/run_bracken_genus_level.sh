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

# Define taxonomy level
bracken_taxonomy_level="G"  # G for Genus, S for Species
bracken_taxonomy_name="Genus" 

# Directory containing Kraken reports
top_level_dir="RNA_PE_Kraken_Standard_DB"   #RNA_single_${bracken_taxonomy_name}__level_kraken_pipeline_samples_outputs_remake

# Directory to save Bracken output files
output_dir="RNA_PE_Standard_DB_Braken_reports_${bracken_taxonomy_name}"     #bracken_RNA_single_${bracken_taxonomy_name}_reports
# Create output directory if it does not exist
mkdir -p "$output_dir"

# Subdirectory suffix
analysis_dir_suffix="_RNA_analysis_pair_Standard_DB"           #_analysis_single_RNA_v5"

# Build database for Bracken if necessary (skip if already built)
bracken_db_dir="/hpc/pmc_kester/fperezmartinez/Standard_DB_Kraken"   #/hpc/pmc_kester/fperezmartinez/kraken2_db_uhgg_v2
if [ ! -d "$bracken_db_dir" ]; then
    echo "Building Bracken database..."
    bracken-build -d "$bracken_db_dir" -t 30 -k 35
fi

# Iterate over each analysis directory
for analysis_dir in ${top_level_dir}/*${analysis_dir_suffix}; do
    echo "Processing directory: $analysis_dir"
    # Extract sample name from the directory name
    sample_name=$(basename "$analysis_dir" "$analysis_dir_suffix")
    echo "Sample name: $sample_name"

    # Path to Kraken report
    kraken_report="$analysis_dir/${sample_name}__StandardDB_kraken_restrictive_trimmed_report.txt"       #_kraken_report.txt"
    echo "Expected Kraken report path: $kraken_report"

    # Output Bracken report filename
    output_bracken_file="${output_dir}/${sample_name}_RNA_PE_bracken_${bracken_taxonomy_level}_report.txt"   # adjust it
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
done

# Deactivate Bracken environment
conda deactivate

echo "Bracken reports successfully created at genus level in directory: $output_dir."

