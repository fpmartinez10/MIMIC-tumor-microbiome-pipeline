#!/bin/bash
#SBATCH -t 2:00:00
#SBATCH --mem=30G
#SBATCH --nodes=10
#SBATCH -o merge_genomes.log
#SBATCH -e merge_genomes.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl

# Define the output file name
output_file="merged_genomes.fna"

# Loop over XX values
for xx in {00..49}; do
    if [ "$xx" != "49" ]; then
        # Loop over YY values from 00 to 99
        for yy in {00..99}; do
            # Check if directory exists
            directory="species_catalogue/MGYG00000${xx}/MGYG00000${xx}${yy}/genome"
            if [ -d "$directory" ]; then
                # Concatenate fna files into the output file
                cat "$directory/MGYG00000${xx}${yy}.fna" >> "$output_file"
            fi
        done
    else
        # For the last directory with YY from 00 to 05
        for yy in {00..05}; do
            directory="species_catalogue/MGYG0000049/MGYG0000049${yy}/genome"
            if [ -d "$directory" ]; then
                cat "$directory/MGYG0000049${yy}.fna" >> "$output_file"
            fi
        done
    fi
done

echo "Merged genomes saved to $output_file"
