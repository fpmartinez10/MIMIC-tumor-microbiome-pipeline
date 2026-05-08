#!/bin/bash
#SBATCH -t 18:15:00
#SBATCH --mem=30G
#SBATCH --nodes=30   # adjust threads in the script according to the number of nodes
#SBATCH -o v3_pipe_log.out
#SBATCH -e v3_pipe_errlog.out
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl #Email to which notifications will be sent

# Activate the conda environment
source /hpc/pmc_kester/fperezmartinez/miniconda3/bin/activate kraken_env

# Define the CRAM sample name variable
cram_sample_name="PMLBM000BIF_PMCRZ214LPN"

# Create a directory to store the analysis outputs
output_dir="${cram_sample_name}_analysis"
mkdir -p "$output_dir"

# Define output braken file name
output_braken_file="${output_dir}/${cram_sample_name}_bracken_report.txt"
# REMEMBER to manually change the Braken taxonomy level (S for Species, G for Genus...)



# Map a MIMIC CRAM file to the GRCh38 reference human genome and then map the unmapped reads in the MIMIC BAM file to the CHM13 reference genome
	# Convert MIMIC CRAM file to BAM format and filter for unmapped reads and output to BAM format
	samtools view -b -T ../MIMIC/references/ref_genome_GRCh38_gencode_v31_CTAT_lib_Oct012019.fa -o "${output_dir}/GRCh38_${cram_sample_name}.bam" \
	../MIMIC/RNAseq/${cram_sample_name}_RNA-Seq.cram

	# Convert the unmapped reads to FASTQ format and simultaneously map them to the CHM13 reference genome using Bowtie2 (testing.bam for 
	# GRCh38_${cram_sample_name}.bam")
	bowtie2 -x CHM13v2_reference_genome/chm13v2.0 -U <(samtools view -h -f 4 "${output_dir}/GRCh38_${cram_sample_name}.bam" | samtools fastq -N -) -S /dev/stdout | \
	samtools fastq -N - > "${output_dir}/CHM13_unmapped_reads_${cram_sample_name}.fastq"

# Remove unnecesary files
rm "${output_dir}/GRCh38_${cram_sample_name}.bam"
rm "${output_dir}/GRCh38_unmapped_reads_${cram_sample_name}.fastq"
rm "${output_dir}/bowtie2_CHM13_unmapped_reads_${cram_sample_name}_CHM13.sam" 


# Count the number of reads in the FastQ file
read_count=$(grep -c '^@' "${output_dir}/CHM13_unmapped_reads_${cram_sample_name}.fastq")
# Print the number of reads
echo "Number of reads in the FastQ file: $read_count"


# Run Trimmomatic
java -jar miniconda3/envs/kraken_env/share/trimmomatic-0.39-2/trimmomatic.jar \
    SE \
    -phred33 \
    -trimlog "${output_dir}/trimlog.txt" \
    "${output_dir}/CHM13_unmapped_reads_${cram_sample_name}.fastq" \
    "${output_dir}/CHM13_unmapped_reads_${cram_sample_name}.trimmed.fastq" \
    ILLUMINACLIP:miniconda3/envs/kraken_env/share/trimmomatic-0.39-2/adapters/TruSeq3-SE.fa:2:30:7 \
    MINLEN:28

# Make directory for the FastQC output
mkdir -p "${output_dir}/${cram_sample_name}_CHM13_unmapped_reads_trimmed_fastqc_output"

# Run FastQC with a previous quality filter
fastq_quality_filter -q 15 -p 50 -i "${output_dir}/CHM13_unmapped_reads_${cram_sample_name}.trimmed.fastq"  | \
fastqc -o "${output_dir}/${cram_sample_name}_CHM13_unmapped_reads_trimmed_fastqc_output" /dev/stdin

# Run Kraken 2 with the pre-built database of UHGG catalog
kraken2 --db /hpc/pmc_kester/fperezmartinez/kraken2_db_uhgg_v2 --threads 15 --output "${output_dir}/${cram_sample_name}_kraken_output.txt" \
"${output_dir}/CHM13_unmapped_reads_${cram_sample_name}.trimmed.fastq" --report "${output_dir}/${cram_sample_name}_kraken_report.txt" --report-zero-counts
# Generate Krona plot (optional)
#ktImportTaxonomy -o "${output_dir}/krona_plot.html" "${output_dir}/kraken_report.txt"


# Deactivate first Conda environment
#source /hpc/pmc_kester/fperezmartinez/miniconda3/bin/deactivate kraken_env
conda deactivate

# Activate Bracken environment
source /hpc/pmc_kester/fperezmartinez/miniconda3/bin/activate bracken_env


# Build database for Bracken
bracken-build -d /hpc/pmc_kester/fperezmartinez/kraken2_db_uhgg_v2 -t 30 -k 35

# Run Bracken
bracken -d /hpc/pmc_kester/fperezmartinez/kraken2_db_uhgg_v2 -i "${output_dir}/${cram_sample_name}_kraken_report.txt" \
 -o "${output_braken_file}" -l S

# Deactivate Conda environment
#source /hpc/pmc_kester/fperezmartinez/miniconda3/bin/deactivate bracken_env
conda deactivate

# remove fastg file that was not trimmed
rm "${output_dir}/CHM13_unmapped_reads_${cram_sample_name}.fastq"
