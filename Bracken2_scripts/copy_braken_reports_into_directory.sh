#!/bin/bash
#SBATCH -t 1:15:00
#SBATCH --mem=10G
#SBATCH --nodes=2
#SBATCH -o copy_braken_reports.log
#SBATCH -e copy_braken_reports.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl #Email to which notifications will be sent

# Sbatch that copies all the braken reports inside the samples_analysis directories into a new directory

# Find all directories containing directories ending with "_analysis_pair_v5"
directories=($(find "RNA_pair_Species_level_kraken_pipeline_samples_outputs" -type d -name "*_analysis_pair_v5"))
echo "$directories"
# Define the destination directory
destination_dir="Pair-end_RNA_Braken_reports"

# Create the destination directory if it does not exist
mkdir -p $destination_dir

# Loop through each directory and copy the Bracken report files
for dir in "${directories[@]}"; do
    # Find the Bracken report file in the current directory
    report_file=$(find "$dir" -maxdepth 1 -name "*_bracken_report.txt")
    
    # Check if a Bracken report file was found
    if [ -n "$report_file" ]; then
        # Copy the file to the destination directory
        cp "$report_file" "$destination_dir"
    else
        echo "No Bracken report file found in $dir"
    fi
done

echo "All Bracken report files have been copied to $destination_dir"
