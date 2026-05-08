#!/bin/bash
#SBATCH -t 2:20:00
#SBATCH --mem=30G
#SBATCH --nodes=10
#SBATCH --ntasks-per-node=1
#SBATCH -o kraken2_log.out
#SBATCH -e kraken2_errlog.out
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl #Email to which notifications will be sent


# Activate the conda environment
source /hpc/pmc_kester/fperezmartinez/miniconda3/bin/activate kraken_env

cram_sample_name="PMLBM000ABS_PMCRZ637RIF"


# Create a directory to store the analysis outputs
output_dir="${cram_sample_name}_kraken2_samples_analysis"
mkdir -p "$output_dir"

# Create a directory to store the kraken2 outputs
kraken_output_dir="$output_dir/kraken_output_${cram_sample_name}"
mkdir -p "$kraken_output_dir"


# Run Kraken 2 with the pre-built database
#kraken2 --db /hpc/pmc_kester/fperezmartinez/kraken2_db_uhgg_v2 --threads 10 --output "$output_dir/$kraken_output_dir/kraken_output.txt" \
 #"$output_dir/5M_fastqc_${cram_sample_name}/5M_unmapped_reads_${cram_sample_name}_CHM13.trimmed.fastq" \
 #--report "$output_dir/$kraken_output_dir/kraken_report.txt" --report-zero-counts

# Generate Krona plot
#ktImportTaxonomy -o "$output_dir/$kraken_output_dir/krona_plot.html" "$output_dir/$kraken_output_dir/kraken_report.txt"



