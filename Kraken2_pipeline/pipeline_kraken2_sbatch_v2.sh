#!/bin/bash
#SBATCH -t 18:15:00
#SBATCH --mem=30G
#SBATCH --nodes=30
#SBATCH --ntasks-per-node=1
#SBATCH -o sample2_test_log.out
#SBATCH -e sample2_test_errlog.out
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl #Email to which notifications will be sent

# Activate the conda environment
source /hpc/pmc_kester/fperezmartinez/miniconda3/bin/activate kraken_env

# Define the CRAM sample name variable
cram_sample_name="PMLBM000ABS_PMCRZ637RIF"

# Create a directory to store the analysis outputs
output_dir="${cram_sample_name}_kraken2_samples_analysis"
mkdir -p "$output_dir"

# Map a MIMIC CRAM file to the GRCh38 reference human genome and then map the unmapped reads in the MIMIC BAM file to the CHM13 reference genome
	# Convert MIMIC CRAM file to BAM format and filter for unmapped reads and output to BAM format
#	samtools view -b -T ../MIMIC/references/ref_genome_GRCh38_gencode_v31_CTAT_lib_Oct012019.fa -o "${output_dir}/GRCh38_${cram_sample_name}.bam" ../MIMIC/RNAseq/${cram_sample_name}_RNA-Seq.cram
#	samtools view -b -f 4 -o "${output_dir}/GRCh38_unmapped_reads_${cram_sample_name}.bam" "${output_dir}/GRCh38_${cram_sample_name}.bam"

	# Convert the unmapped reads to FASTQ format
#	samtools fastq -N "${output_dir}/GRCh38_unmapped_reads_${cram_sample_name}.bam" > "${output_dir}/GRCh38_unmapped_reads_${cram_sample_name}.fastq"

	# Map unmapped reads to the CHM13 reference genome using Bowtie2
	bowtie2 -x references/chm13v2.0 -U "${output_dir}/GRCh38_unmapped_reads_${cram_sample_name}.fastq" -S "${output_dir}/bowtie2_${cram_sample_name}_CHM13.sam" && \
	# Extract the unmapped reads to a SAM file
	samtools view -h -f 4 -o "${output_dir}/bowtie2_CHM13_unmapped_reads_${cram_sample_name}_CHM13.sam" "${output_dir}/bowtie2_${cram_sample_name}_CHM13.sam"

# Create directory to store the fastqc output
mkdir -p "${output_dir}/5M_fastqc_${cram_sample_name}"

# Convert SAM to FASTQ
samtools fastq -N -s "${output_dir}/5M_unmapped_reads_${cram_sample_name}_CHM13.fastq" "${output_dir}/bowtie2_CHM13_unmapped_reads_${cram_sample_name}_CHM13.sam" > "${output_dir}/5M_unmapped_reads_${cram_sample_name}_CHM13.fastq" 

# Count the number of reads in the FastQ file
read_count=$(grep -c '^@' "${output_dir}/5M_unmapped_reads_${cram_sample_name}_CHM13.fastq")

# Print the number of reads
echo "Number of reads in the FastQ file: $read_count"


# Run Trimmomatic
java -jar miniconda3/envs/kraken_env/share/trimmomatic-0.39-2/trimmomatic.jar \
    SE \
    -phred33 \
    -trimlog "${output_dir}/5M_fastqc_${cram_sample_name}/trimlog.txt" \
    "${output_dir}/5M_unmapped_reads_${cram_sample_name}_CHM13.fastq" \
    "${output_dir}/5M_fastqc_${cram_sample_name}/5M_unmapped_reads_${cram_sample_name}_CHM13.trimmed.fastq" \
    ILLUMINACLIP:miniconda3/envs/kraken_env/share/trimmomatic-0.39-2/adapters/TruSeq3-SE.fa:2:30:7 \
    MINLEN:28

# Create directory to store the fastqc output
mkdir -p "${output_dir}/5M_unmapped_reads_${cram_sample_name}_trimmed_fastqc_output"

# Run FastQC with a previous quality filter
fastq_quality_filter -q 15 -p 50 -i "${output_dir}/5M_fastqc_${cram_sample_name}/5M_unmapped_reads_${cram_sample_name}_CHM13.trimmed.fastq" | \
fastqc -o "${output_dir}/5M_unmapped_reads_${cram_sample_name}_trimmed_fastqc_output" /dev/stdin

