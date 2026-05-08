#!/bin/bash
#SBATCH -t 1:20:00
#SBATCH --mem=20G
#SBATCH --nodes=2
#SBATCH -o create_test_cram.log
#SBATCH -e create_test_cram.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl #Email to which notifications will be sent

# Variables
cram_sample_name="PMLBM000DSH_PMCRZ978AEB" # Replace with your actual sample name
input_cram_file="../MIMIC/RNAseq/${cram_sample_name}_RNA-Seq.cram"
output_cram_file="${cram_sample_name}_RNA-Seq_test.cram"
num_reads=1000 # Number of reads to extract

# Check if samtools is installed
if ! command -v samtools &> /dev/null
then
    echo "samtools could not be found. Please install samtools first."
    exit
fi

# Extract the first N reads
samtools view -H "$input_cram_file" > header.sam # Extract the header
samtools view "$input_cram_file" | head -n $num_reads > body.sam # Extract the first N reads
cat header.sam body.sam | samtools view -C -o "$output_cram_file" -T ../MIMIC/references/ref_genome_GRCh38_gencode_v31_CTAT_lib_Oct012019.fa # Combine header and body, then convert to CRAM

# Cleanup intermediate files
rm header.sam body.sam

echo "Created test CRAM file with the first $num_reads reads: $output_cram_file"

