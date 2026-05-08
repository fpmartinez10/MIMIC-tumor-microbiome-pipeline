#!/bin/bash
#SBATCH -t 16:15:00
#SBATCH --mem=120G
#SBATCH --nodes=30
#SBATCH -o input_for_pathseq.log
#SBATCH -e input_for__pathseq.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl #Email to which notifications will be sent

# Activate the conda environment
source /hpc/pmc_kester/fperezmartinez/miniconda3/bin/activate pathseq_env_2

# Create patseq dictionary from the reference merged UHGG species genomes
gatk CreateSequenceDictionary \
    -R merged_genomes.fa \
    -O merged_genomes.dict


# Create a directory to store split FASTA files
mkdir split_fa_files

# Split the input FASTA file while preserving complete entries
awk '/^>/{close(f); f="split_fa_files/"($0 ".fa")} {print > f}' merged_genomes.fa

# Index each split FASTA file separately
for fasta_file in split_fa_files/*.fa; do
    gatk BwaMemIndexImageCreator \
        -I $fasta_file \
        -O ${fasta_file}.img
done

# Merge the index files into a single image file
gatk MergeBwaMemIndexImageFiles \
    $(ls split_fa_files/*.fa.img) \
    -O merged_genomes.img

# Clean up intermediate index files
rm split_fa_files/*.fa.img














