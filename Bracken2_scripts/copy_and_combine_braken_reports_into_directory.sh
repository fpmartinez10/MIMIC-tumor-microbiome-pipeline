#!/bin/bash
#SBATCH -t 1:15:00
#SBATCH --mem=10G
#SBATCH --nodes=1
#SBATCH -o copy_and_combine_braken_reports.log
#SBATCH -e copy_and_combine_braken_reports.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl #Email to which notifications will be sent

# Sbatch that copies all the braken reports inside the samples_analysis directories into a new directory
# and combines all braken reports' files of one directory into a combined file
# Directory containing the combined Bracken output files
# Define the destination directory
destination_dir="RNA_PE_Standard_DB_Braken_reports"
OUTPUT_FILE="RNA_PE_StandardDB_Species_combined_bracken_report"
SCRIPT_PATH="combine_bracken_outputs.py"

# Find all directories containing directories ending with "_RNA_analysis_pair_Standard_DB"
directories=($(find "RNA_PE_Kraken_Standard_DB" -type d -name "*_RNA_analysis_pair_Standard_DB"))
echo "$directories"
# Define the destination directory
destination_dir="RNA_PE_Standard_DB_Braken_reports"

# Create the destination directory if it does not exist
mkdir -p $destination_dir

# Loop through each directory and copy the Bracken report files
for dir in "${directories[@]}"; do
    # Find the Bracken report file in the current directory
    report_file=$(find "$dir" -maxdepth 1 -name "*_bracken_restrictive_trimmed_report.txt")
    
    # Check if a Bracken report file was found
    if [ -n "$report_file" ]; then
        # Copy the file to the destination directory
        cp "$report_file" "$destination_dir"
    else
        echo "No Bracken report file found in $dir"
    fi
done

echo "All Bracken report files have been copied to $destination_dir"



# Collect all the Bracken output files
FILES=($destination_dir/*_bracken_restrictive_trimmed_report.txt)

# Run the combine_bracken_output.py script
python $SCRIPT_PATH --files "${FILES[@]}" -o $OUTPUT_FILE

# Remove the direcotry with all the bracken reports
rm -r "$destination_dir"

