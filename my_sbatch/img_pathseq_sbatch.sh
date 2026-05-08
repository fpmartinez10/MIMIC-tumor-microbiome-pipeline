#!/bin/bash
#SBATCH -t 16:15:00
#SBATCH --mem=320G
#SBATCH --nodes=8
#SBATCH -o img_pathseq.log
#SBATCH -e img_pathseq.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl #Email to which notifications will be sent

# Activate the conda environment
source /hpc/pmc_kester/fperezmartinez/miniconda3/bin/activate pathseq_env_2


gatk BwaMemIndexImageCreator \
	-I merged_genomes.fa \
	-O merged_genomes.img








# Create a directory to store split FASTA files if it doesn't exist
#mkdir -p split_fa_files

# Split the input FASTA file while preserving complete entries if split files don't exist
#if ! ls split_fa_files/*.fa >/dev/null 2>&1; then
#    awk '/^>/{close(f); f="split_fa_files/"($0 ".fa")} {print > f}' merged_genomes.fa
#fi

# Index each split FASTA file separately
#for fasta_file in split_fa_files/*.fa; do
    # Check if the index file already exists, if not then index the file
#    if [ ! -f ${fasta_file}.img ]; then
#        gatk BwaMemIndexImageCreator \
#            -I $fasta_file \
#            -O ${fasta_file}.img
#    fi
#done

# Merge the index files into a single image file if it doesn't exist
#if [ ! -f merged_genomes.img ]; then
#    gatk MergeBwaMemIndexImageFiles \
#        $(ls split_fa_files/*.fa.img) \
#        -O merged_genomes.img
#fi

# Clean up intermediate index files
#rm -f split_fa_files/*.fa.img













