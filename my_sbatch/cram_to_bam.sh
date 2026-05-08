#!/bin/bash
#SBATCH -t 10:15:00
#SBATCH --mem=60G
#SBATCH --nodes=1
#SBATCH -o cram_to_bam.log
#SBATCH -e cram_to_bam.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl #Email to which notifications will be sent


# Run the samtools command
samtools view -b -T /hpc/pmc_kester/MIMIC/references/Homo_sapiens_assembly38.fasta /hpc/pmc_kester/MIMIC/WGS/PMLBM000DYJ_PMCRZ393AKR_WGS.cram -o /hpc/pmc_kester/fperezmartinez/DNA_Kraken_Standard_DB_test/PMLBM000DYJ_PMCRZ393AKR_DNA_Standard_DB_test/GRCh38_PMLBM000DYJ_PMCRZ393AKR.bam

