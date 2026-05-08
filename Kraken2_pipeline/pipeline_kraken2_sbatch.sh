#!/bin/bash
#SBATCH -t 0:15:00
#SBATCH --mem=10G
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=1
#SBATCH -o 5M_log.out
#SBATCH -e 5M_errlog.out
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl #Email to which notifications will be sent



# Map a MIMIC CRAM file to the GRCh38 reference human genome and then map the unmapped reads in the MIMIC BAM file to the CHM13 reference genome

	# Convert MIMIC CRAM file to BAM format
	#samtools view -b -T ../MIMIC/references/ref_genome_GRCh38_gencode_v31_CTAT_lib_Oct012019.fa ../MIMIC/RNAseq/PMABM000ASJ_PMCRZ938MJJ_RNA-Seq.cram | \

	# Filter for unmapped reads and output to BAM format
	#samtools view -b -f 4 - | \

	# Map unmapped reads to the CHM13 reference genome using Bowtie2
	#bowtie2 -x references/chm13v2.0 -U - -S bowtie2_unmapped_PMABM000ASJ_PMCRZ938MJJ_CHM13.sam && \

	# Extract the unmapped reads to a SAM file
	#samtools view -h -f 4 -o bowtie2_5M_unmapped_reads_PMABM000ASJ_PMCRZ938MJJ_CHM13.sam bowtie2_unmapped_PMABM000ASJ_PMCRZ938MJJ_CHM13.sam

# Create directory to store the fastqc output
#mkdir -p  5M_fastqc_PMABM000ASJ_PMCRZ938MJJ

# Convert SAM to FASTQ
#samtools fastq -N -s 5M_unmapped_reads_PMABM000ASJ_PMCRZ938MJJ_CHM13.fastq bowtie2_5M_unmapped_reads_PMABM000ASJ_PMCRZ938MJJ_CHM13.sam > 5M_unmapped_reads_PMABM000ASJ_PMCRZ938MJJ_CHM13.fastq


# Run Trimmomatic
java -jar miniconda3/envs/kraken_env/share/trimmomatic-0.39-2/trimmomatic.jar \
    SE \
    -phred33 \
    -trimlog 5M_fastqc_PMABM000ASJ_PMCRZ938MJJ/trimlog.txt \
    5M_unmapped_reads_PMABM000ASJ_PMCRZ938MJJ_CHM13.fastq \
    5M_fastqc_PMABM000ASJ_PMCRZ938MJJ/5M_unmapped_reads_PMABM000ASJ_PMCRZ938MJJ_CHM13.trimmed.fastq \
    ILLUMINACLIP:miniconda3/envs/kraken_env/share/trimmomatic-0.39-2/adapters/TruSeq3-SE.fa:2:30:7 \
    MINLEN:28 

# Create directory to store the fastqc output
mkdir -p  5M_unmapped_reads_PMABM000ASJ_PMCRZ938MJJ_trimmed_fastqc_output


# Run FastQC with a previous quallity filter
fastq_quality_filter -q 15 -p 50 -i 5M_fastqc_PMABM000ASJ_PMCRZ938MJJ/5M_unmapped_reads_PMABM000ASJ_PMCRZ938MJJ_CHM13.trimmed.fastq | \
fastqc -o 5M_unmapped_reads_PMABM000ASJ_PMCRZ938MJJ_trimmed_fastqc_output /dev/stdin


