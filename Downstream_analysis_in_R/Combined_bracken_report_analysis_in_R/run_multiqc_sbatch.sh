#!/bin/bash
#SBATCH -t 1:15:00
#SBATCH --mem=10G
#SBATCH --nodes=2
#SBATCH -o copy_fastqc_files.log
#SBATCH -e copy_fastqc_files.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl # Email to which notifications will be sent

# SBATCH script to copy all FastQC files inside the samples_analysis directories into a new directory
# and run MULTIQC on those fastqc files

# Define the destination directory
destination_dir="MultiQC_files_single_RNA"

# Check if the destination directory exists and contains files
if [ -d "$destination_dir" ] && [ "$(ls -A $destination_dir)" ]; then
    echo "$destination_dir already exists and contains files. Skipping the copying step."
else
    # Find all directories containing files ending with "_analysis"
    directories=$(find Species_level_kraken_pipeline_samples_outputs -type d -name "*_analysis")
    echo "$directories"

    # Create the destination directory if it does not exist
    mkdir -p "$destination_dir"

    # Loop through each directory and copy the FastQC files
    for dir in $directories; do
        # Find the directories with the FastQC files
        fastq_directory=$(find "$dir" -maxdepth 1 -type d -name "*_trimmed_fastqc_output")

        # Check if a FastQC directory was found
        if [ -n "$fastq_directory" ]; then
            # Get the sample name (i.e., the PMLBM000ABS_PMCRZ637RIF in the PMLBM000ABS_PMCRZ637RIF_analysis directory)
            sample_name=$(basename "$dir" | sed 's/_analysis//')
            
            # Find the FastQC file in the current directory
            fastqc_file=$(find "$fastq_directory" -maxdepth 1 -name "stdin_fastqc.zip")
            if [ -n "$fastqc_file" ]; then
                # Copy the file to the destination directory
                cp "$fastqc_file" "$destination_dir/${sample_name}_stdin_fastqc.zip"
                echo "$fastqc_file copied to $destination_dir as ${sample_name}_stdin_fastqc.zip"
            else
                echo "No FastQC file found in $fastq_directory"
            fi
        else
            echo "No FastQC directory found in $dir"
        fi
    done
fi



# Activate the conda environment
source /hpc/pmc_kester/fperezmartinez/miniconda3/bin/activate kraken_env

# Run MultiQC on the files in the destination directory
multiqc "$destination_dir" -o "."

echo "MultiQC report generated in the current directory"
