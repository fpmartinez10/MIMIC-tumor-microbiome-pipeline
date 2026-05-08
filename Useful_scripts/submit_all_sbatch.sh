#!/bin/bash
#SBATCH -t 1:15:00
#SBATCH --mem=4G
#SBATCH --nodes=1
#SBATCH -o submit_all_sbatch.log
#SBATCH -e submit_all_sbatch.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl #Email to which notifications will be sent

# Specify the directory containing the sbatch files
sbatch_dir="pipeline_v5_testing_sbatches" #braken_sbatches_for_all_samples_genus_level

# Find all sbatch files in the specified directory
sbatch_files=$(find "$sbatch_dir" -name "*.sh")

# Loop over each sbatch file and submit it
for sbatch_file in $sbatch_files; do
  echo "Submitting $sbatch_file..."
  sbatch "$sbatch_file"
done

echo "All jobs have been submitted."

