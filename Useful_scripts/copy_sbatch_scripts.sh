#!/bin/bash
#SBATCH -t 2:20:00
#SBATCH --mem=20G
#SBATCH --nodes=8
#SBATCH --ntasks-per-node=4
#SBATCH -o copy_sbatch_log.out
#SBATCH -e copy_sbatch_errlog.out
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl #Email to which notifications will be sent

# Activate the conda environment
source /hpc/pmc_kester/fperezmartinez/miniconda3/bin/activate kraken_env


# Source directory where the original sbatch file is located
source_dir="MIMIC_omics"

# Target directory where copies will be created
target_dir="pipeline_v5_testing_sbatches" #braken_sbatches_for_all_samples_genus_level
mkdir -p "$target_dir"

# Original sbatch file name
sbatch_file="pipeline_kraken2_sbatch_v5.sh" #bracken2_sbatch.sh

# List of cram files
cram_files=(../MIMIC/RNAseq/*_RNA-Seq.cram)

# Iterate over each cram file
for cram_file_path in "${cram_files[@]}"; do
	# Extract the base name of the cram file
	cram_file_name=$(basename "$cram_file_path")
	# Remove the "_RNA-Seq.cram" suffix
	sample_name="${cram_file_name%_RNA-Seq.cram}"
	# Name for the copied sbatch file
	new_sbatch_file_name="${sample_name}_${sbatch_file}" 
	# Copy the sbatch file to the target directory with the new name
	cp "$source_dir/$sbatch_file" "$target_dir/$new_sbatch_file_name"
	# Replace the 'cram_sample_name' variable in the copied sbatch file
	sed -i "s/cram_sample_name=\".*\"/cram_sample_name=\"$sample_name\"/" "$target_dir/$new_sbatch_file_name"
done

