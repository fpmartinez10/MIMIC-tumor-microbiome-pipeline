#!/bin/bash
#SBATCH -t 0:20:00
#SBATCH --mem=10G
#SBATCH --nodes=10
#SBATCH --ntasks-per-node=4
#SBATCH -o log.out
#SBATCH -e errlog.out
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl #Email to which notifications will be sent

# Total reads
total_reads=$(samtools view -c ../MIMIC/RNAseq/PMABM000ASJ_PMCRZ938MJJ_RNA-Seq.cram)

# Mapped reads
mapped_reads=$(samtools view -c -F 4  ../MIMIC/RNAseq/PMABM000ASJ_PMCRZ938MJJ_RNA-Seq.cram)

# Unmapped reads
unmapped_reads=$((total_reads - mapped_reads))

# Display summary
echo "Total reads: $total_reads"
echo "Mapped reads: $mapped_reads"
echo "Unmapped reads: $unmapped_reads"




