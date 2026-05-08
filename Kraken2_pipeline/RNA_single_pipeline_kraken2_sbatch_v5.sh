#!/bin/bash
#SBATCH -t 16:00:00  # Job run time
#SBATCH --mem=30G  # Memory allocation
#SBATCH --nodes=1  # Number of nodes
#SBATCH --ntasks=4  # Number of tasks
#SBATCH -o RNA_single_v5_pipe.log  # Standard output log
#SBATCH -e RNA_single_v5_pipe.err  # Standard error log
#SBATCH --mail-type=BEGIN,END,FAIL  # Email notifications
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl  # Email address for notifications

# Kraken2 pipeline to analyse RNA-seq gut microbiome data obtained from children with high grade brain tumors
# This version includes TruSeq3-SE-2 adapters in Trimmomatic whoch removes poly-A, C, T and G and includes 
# other popular Illumina adapters. Moreover, the names of the fastqc outputs were modified in order to
# be able to use them with multiqc for quality checks.

# Activate the conda environment
source /hpc/pmc_kester/fperezmartinez/miniconda3/bin/activate kraken_env

# Define variables
cram_sample_name="PMLBM000BIF_PMCRZ214LPN"
output_dir="${cram_sample_name}_analysis_single_RNA_v5"
GRCh38_reference_genome_path="../MIMIC/references/ref_genome_GRCh38_gencode_v31_CTAT_lib_Oct012019.fa"
cram_file_path="../MIMIC/RNAseq/${cram_sample_name}_RNA-Seq.cram"
bam_output="${output_dir}/GRCh38_${cram_sample_name}.bam"
unmapped_reads="${output_dir}/${cram_sample_name}_unmapped_reads.fastq"
CHM13_reference_genome_path="CHM13v2_reference_genome/chm13v2.0"
aligned_reads_sam="${output_dir}/CHM13_${cram_sample_name}_aligned_reads.sam"
aligned_reads_fastq="${output_dir}/CHM13_unmapped_reads_${cram_sample_name}.fastq"
output_braken_file="${output_dir}/${cram_sample_name}_bracken_report.txt"
trimmed_reads="${output_dir}/CHM13_unmapped_reads_${cram_sample_name}.trimmed.fastq"
filtered_reads="${output_dir}/${cram_sample_name}_trimmed_filtered.fastq"

# Create output directory
mkdir -p "$output_dir"

# Convert CRAM to BAM
if [ ! -f "$bam_output" ]; then
    echo "Converting CRAM to BAM..."
    samtools view -b -T "$GRCh38_reference_genome_path" "$cram_file_path" -o "$bam_output"
    if [ $? -ne 0 ]; then
        echo "Error: Failed to convert CRAM to BAM"
        exit 1
    fi
fi

# Check if BAM file is valid
echo "Checking BAM file..."
samtools quickcheck -v "$bam_output"
if [ $? -ne 0 ]; then
    echo "Error: BAM file is not valid"
    exit 1
fi

# Extract unmapped reads
if [ ! -s "$unmapped_reads" ]; then
    echo "Extracting unmapped reads..."
    samtools fastq -@ 2 -f 4 -N -s /dev/null -n "$bam_output" > "$unmapped_reads"
    if [ $? -ne 0 ]; then
        echo "Error: Failed to extract unmapped reads"
        exit 1
    fi
fi

# Verify if the unmapped reads FASTQ file is not empty
if [ ! -s "$unmapped_reads" ]; then
    echo "Error: Unmapped reads FASTQ file is empty. Check samtools command and inputs."
    exit 1
fi

# Map the single-end unmapped reads to the CHM13 reference genome
if [ ! -f "$aligned_reads_fastq" ]; then
    echo "Mapping single-end unmapped reads to CHM13 reference genome..."
    echo "$CHM13_reference_genome_path"
    echo "$unmapped_reads"
    bowtie2 -p 4 -x "$CHM13_reference_genome_path" -U "$unmapped_reads" | \
    samtools view -Sb - | \
    tee "$aligned_reads_sam" | \
    samtools fastq -@ 2 -N - > "$aligned_reads_fastq"
else
    echo "FASTQ file already exists: $aligned_reads_fastq"
fi

# Verify if the aligned reads FASTQ file is not empty
if [ ! -s "$aligned_reads_fastq" ]; then
    echo "Error: Aligned reads FASTQ file is empty. Check bowtie2 command and inputs."
    exit 1
fi

# Convert SAM to BAM, sort and index BAM file
if [ ! -f "${aligned_reads_sam%.sam}.sorted.bam" ]; then
    echo "Converting SAM to BAM, sorting and indexing..."
    samtools view -@ 4 -bS "$aligned_reads_sam" | \
    samtools sort -@ 4 -o "${aligned_reads_sam%.sam}.sorted.bam" -
    samtools index "${aligned_reads_sam%.sam}.sorted.bam"
else
    echo "Sorted BAM file already exists: ${aligned_reads_sam%.sam}.sorted.bam"
fi

# Extract unmapped reads from BAM
if [ ! -f "${aligned_reads_sam%.sam}.unmapped.fastq" ]; then
    echo "Extracting unmapped reads from BAM..."
    samtools fastq -@ 2 -N -f 4 "${aligned_reads_sam%.sam}.sorted.bam" -0 "${aligned_reads_sam%.sam}.unmapped.fastq"
else
    echo "Unmapped reads already extracted."
fi

# Run Trimmomatic on the extracted unmapped reads
if [ ! -f "$trimmed_reads" ]; then
    echo "Running Trimmomatic..."
    java -jar miniconda3/envs/kraken_env/share/trimmomatic-0.39-2/trimmomatic.jar \
        SE -phred33 \
        "${aligned_reads_sam%.sam}.unmapped.fastq" "$trimmed_reads" \
        ILLUMINACLIP:miniconda3/envs/kraken_env/share/trimmomatic-0.39-2/adapters/TruSeq3-SE-2.fa:2:30:7 \
        MINLEN:28
else
    echo "Trimmed reads already exist."
fi

# Run FastQC with a quality filter on trimmed reads
if [ ! -f "$filtered_reads" ]; then
    echo "Running FastQC quality filter..."
    fastq_quality_filter -q 15 -p 50 -i "$trimmed_reads" -o "$filtered_reads"
else
    echo "Fastq quality filter output already exists: $filtered_reads"
fi

# Run FastQC on the filtered trimmed reads
if [ ! -d "${output_dir}/${cram_sample_name}_trimmed_reads_fastqc_output" ]; then
    echo "Running FastQC..."
    mkdir -p "${output_dir}/${cram_sample_name}_trimmed_reads_fastqc_output"
    fastqc -o "${output_dir}/${cram_sample_name}_trimmed_reads_fastqc_output" "$filtered_reads"
else
    echo "FastQC output already exists."
fi

# Run Kraken 2 on the filtered reads
kraken_output="${output_dir}/${cram_sample_name}_kraken_output.txt"
kraken_report="${output_dir}/${cram_sample_name}_kraken_report.txt"
if [ ! -f "$kraken_report" ]; then
    echo "Running Kraken 2..."
    kraken2 --db /hpc/pmc_kester/fperezmartinez/kraken2_db_uhgg_v2 --threads 15 \
        --output "$kraken_output" --report "$kraken_report" \
        --report-zero-counts "$filtered_reads"
else
    echo "Kraken report already exists."
fi

# Deactivate Kraken environment and activate Bracken environment
conda deactivate
source /hpc/pmc_kester/fperezmartinez/miniconda3/bin/activate bracken_env

# Build database for Bracken if necessary (skip if already built)
bracken_db_dir="/hpc/pmc_kester/fperezmartinez/kraken2_db_uhgg_v2"
if [ ! -d "$bracken_db_dir" ]; then
    echo "Building Bracken database..."
    bracken-build -d "$bracken_db_dir" -t 30 -k 35
fi

# Run Bracken
if [ ! -f "$output_braken_file" ]; then
    echo "Running Bracken..."
    bracken -d "$bracken_db_dir" -i "$kraken_report" -o "$output_braken_file" -l S
else
    echo "Bracken report already exists."
fi

# Deactivate Bracken environment
conda deactivate

# Remove specified files
echo "Cleaning up intermediate files..."
rm -f "$bam_output" "$unmapped_reads" "$aligned_reads_sam" "$aligned_reads_fastq" "$trimmed_reads" "$filtered_reads" "*_aligned_reads.*"

echo "Pipeline completed successfully."

