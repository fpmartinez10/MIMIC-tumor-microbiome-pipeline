#!/bin/bash
#SBATCH -t 1:15:00
#SBATCH --mem=10G
#SBATCH --nodes=2
#SBATCH -o combine_braken_reports.log
#SBATCH -e combine_braken_reports.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl #Email to which notifications will be sent

# Sbatch that combines all braken reports' files of one directory into a combined file


# Directory containing the combined Bracken output files
BRACKEN_DIR="../Pair-end_RNA_Species_Braken_reports"
OUTPUT_FILE="../Pair-end_species_combined_bracken_output.txt"
SCRIPT_PATH="combine_bracken_outputs.py"

# Collect all the Bracken output files
FILES=($BRACKEN_DIR/*_bracken_report.txt)

# Run the combine_bracken_output.py script
python $SCRIPT_PATH --files "${FILES[@]}" -o $OUTPUT_FILE

