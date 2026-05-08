#!/bin/bash
#SBATCH -t 1:00:00
#SBATCH --mem=4G
#SBATCH -o download_log.out
#SBATCH -e download_err.out

# Load wget module if needed
module load lftp

# URL to the kraken2_db_uhgg_v2 directory
URL="https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-gut/v2.0/kraken2_db_uhgg_v2/"

# Destination directory where the files will be downloaded
DEST_DIR="/hpc/pmc_kester/fperezmartinez/kraken2_db_uhgg_v2"

# Navigate to the destination directory
cd "$DEST_DIR" || exit

# Use lftp to download the directory
lftp -c "open '$URL'; mirror -c"

# Exit with the appropriate status
exit $?

