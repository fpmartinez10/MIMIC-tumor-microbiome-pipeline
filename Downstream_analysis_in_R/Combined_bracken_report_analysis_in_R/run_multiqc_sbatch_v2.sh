#!/bin/bash
#SBATCH -t 1:15:00
#SBATCH --mem=10G
#SBATCH --nodes=1
#SBATCH -o run_multiqc.log
#SBATCH -e run_multiqc.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl # Email to which notifications will be sent

# SBATCH script to copy all FastQC files inside the samples_analysis directories into a new directory
# and run MULTIQC on those fastqc files. This second version has added variable names to easily modify them 
# for reusing the script in other files

# Define the input directory where the sample files obtained after kraken analysis are
input_directory="RNA_pair_Species_level_kraken_pipeline_samples_outputs_remake"

# Define sample files suffix
samples_suffix="_analysis_pair_RNA_v5"

# Define fastqc directory suffix
fastqc_directory_suffix="_trimmed_reads_fastqc_output"

# Define fastq files suffix
fastq_suffix="_trimmed_filtered_fastqc.zip"

# Define the destination directory (output directory name)
destination_dir="MultiQC_files_Single_RNA" 



# Check if the destination directory exists and contains files
if [ -d "$destination_dir" ] && [ "$(ls -A $destination_dir)" ]; then
    echo "$destination_dir already exists and contains files. Skipping the copying step."
else
    # Find all directories containing files ending with "$samples_suffix"
    directories=$(find "$input_directory" -type d -name "*${samples_suffix}") 
    echo "$directories"

    # Create the destination directory if it does not exist
    mkdir -p "$destination_dir"

    # Loop through each directory and copy the FastQC files
    for dir in $directories; do
        # Find the directories with the FastQC files
        fastq_directory=$(find "$dir" -maxdepth 1 -type d -name "*${fastqc_directory_suffix}")

        # Check if a FastQC directory was found
        if [ -n "$fastq_directory" ]; then
            # Get the sample name (i.e., the PMLBM000ABS_PMCRZ637RIF in the PMLBM000ABS_PMCRZ637RIF_analysis directory)
            sample_name=$(basename "$dir" | sed 's/${samples_suffix}//')
            
            # Find the FastQC file in the current directory
            fastqc_file=$(find "$fastq_directory" -maxdepth 1 -name "*${fastq_suffix}")
            if [ -n "$fastqc_file" ]; then
                # Copy the file to the destination directory
                cp "$fastqc_file" "$destination_dir/${sample_name}_${fastq_suffix}"
                echo "$fastqc_file copied to $destination_dir as ${sample_name}_${fastq_suffix}"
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
