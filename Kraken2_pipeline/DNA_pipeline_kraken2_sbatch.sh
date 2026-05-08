#!/bin/bash
#SBATCH -t 48:00:00  # Job run time
#SBATCH --mem=30G  # Memory allocation
#SBATCH --nodes=1  # Number of nodes
#SBATCH --ntasks=4  # Number of tasks
#SBATCH -o DNA_v5_pipe.log  # Standard output log
#SBATCH -e DNA_v5_pipe.err  # Standard error log
#SBATCH --mail-type=BEGIN,END,FAIL  # Email notifications
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl  # Email address for notifications

# Kraken2 pipeline to analyse DNA WGS gut microbiome data obtained from children with high grade brain tumors

# Activate the conda environment
source /hpc/pmc_kester/fperezmartinez/miniconda3/bin/activate kraken_env

# Define variables
cram_sample_name="PMLBM000KZJ_PMCRZ252ZYT"
output_dir="${cram_sample_name}_DNA_analysis_pair"
GRCh38_reference_genome_path="../MIMIC/references/Homo_sapiens_assembly38.fasta"
cram_file_path="../MIMIC/WGS/${cram_sample_name}_WGS.cram" #short_PMLBM000KZJ_PMCRZ252ZYT_WGS.cram" 
bam_output="${output_dir}/GRCh38_${cram_sample_name}.bam"
unmapped_reads_1="${output_dir}/${cram_sample_name}_unmapped_reads_1.fastq"
unmapped_reads_2="${output_dir}/${cram_sample_name}_unmapped_reads_2.fastq"
aligned_reads_sam="${output_dir}/CHM13_${cram_sample_name}_aligned_reads.sam"
aligned_reads_fastq="${output_dir}/CHM13_unmapped_reads_${cram_sample_name}.fastq"
output_braken_file="${output_dir}/${cram_sample_name}_bracken_report.txt"
trimmed_reads_1="${output_dir}/CHM13_unmapped_reads_${cram_sample_name}.trimmed_1.fastq"
trimmed_reads_2="${output_dir}/CHM13_unmapped_reads_${cram_sample_name}.trimmed_2.fastq"
filtered_reads_1="${output_dir}/${cram_sample_name}_trimmed_1_filtered.fastq"
filtered_reads_2="${output_dir}/${cram_sample_name}_trimmed_2_filtered.fastq"

# Create output directory
mkdir -p "$output_dir"


# Map a MIMIC CRAM file to the GRCh38 reference human genome if BAM file does not exist
if [ ! -f "$bam_output" ]; then
    echo "Converting CRAM to BAM..."
    samtools view -b -T "$GRCh38_reference_genome_path" "$cram_file_path" -o "$bam_output"
else
    echo "BAM file already exists: $bam_output"
fi

# Extract paired-end unmapped reads from the BAM file to FASTQ format if FASTQ files do not exist
if [ ! -f "$unmapped_reads_1" ] || [ ! -f "$unmapped_reads_2" ]; then
    echo "Extracting paired-end unmapped reads to FASTQ..."
    samtools fastq -@ 2 -f 12 -N -1 "$unmapped_reads_1" -2 "$unmapped_reads_2" -0 /dev/null -s /dev/null -n "$bam_output"
else
    echo "FASTQ files already exist: $unmapped_reads_1 and $unmapped_reads_2"
fi


# Map the paired-end unmapped reads to the CHM13 reference genome
if [ ! -f "$aligned_reads_fastq" ]; then
    echo "Mapping paired-end unmapped reads to CHM13 reference genome..."
    bowtie2 -p 4 -x CHM13v2_reference_genome/chm13v2.0 -1 "$unmapped_reads_1" -2 "$unmapped_reads_2" | \
    samtools view -Sb - | \
    tee "$aligned_reads_sam" | \
    samtools fastq -@ 2 -N - > "$aligned_reads_fastq"
else
    echo "FASTQ file already exists: $aligned_reads_fastq"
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
if [ ! -f "${aligned_reads_sam%.sam}.unmapped_1.fastq" ] || [ ! -f "${aligned_reads_sam%.sam}.unmapped_2.fastq" ]; then
    echo "Extracting unmapped reads from BAM..."
    samtools fastq -@ 2 -N -f 4 "${aligned_reads_sam%.sam}.sorted.bam" \
    -1 "${aligned_reads_sam%.sam}.unmapped_1.fastq" \
    -2 "${aligned_reads_sam%.sam}.unmapped_2.fastq"
else
    echo "Unmapped reads already extracted."
fi

# Run Trimmomatic on the extracted unmapped reads
if [ ! -f "$trimmed_reads_1" ] || [ ! -f "$trimmed_reads_2" ]; then
    echo "Running Trimmomatic..."
    java -jar miniconda3/envs/kraken_env/share/trimmomatic-0.39-2/trimmomatic.jar \
        PE -phred33 -trimlog "${output_dir}/trimlog.txt" \
        "${aligned_reads_sam%.sam}.unmapped_1.fastq" "${aligned_reads_sam%.sam}.unmapped_2.fastq" \
        "$trimmed_reads_1" "${output_dir}/CHM13_unmapped_reads_${cram_sample_name}.trimmed_1_unpaired.fastq" \
        "$trimmed_reads_2" "${output_dir}/CHM13_unmapped_reads_${cram_sample_name}.trimmed_2_unpaired.fastq" \
        ILLUMINACLIP:miniconda3/envs/kraken_env/share/trimmomatic-0.39-2/adapters/TruSeq3-PE-3.fa:2:30:7 \
        MINLEN:28
else
    echo "Trimmed reads already exist."
fi


# Run FastQC with a quality filter on trimmed paired-end reads
if [ ! -f "$filtered_reads_1" ] || [ ! -f "$filtered_reads_2" ]; then
    echo "Running FastQC quality filter..."
    fastq_quality_filter -q 15 -p 50 -i "$trimmed_reads_1" > "$filtered_reads_1"
    fastq_quality_filter -q 15 -p 50 -i "$trimmed_reads_2" > "$filtered_reads_2"
else
    echo "Fastq quality filter output already exists: $filtered_reads_1 "
    echo "Fastq quality filter output already exists: $filtered_reads_2 "
fi

# Run FastQC on the filtered trimmed reads
if [ ! -d "${output_dir}/${cram_sample_name}_trimmed_reads_fastqc_output" ]; then
    echo "Running FastQC..."
    mkdir -p "${output_dir}/${cram_sample_name}_trimmed_reads_fastqc_output"
    fastqc -o "${output_dir}/${cram_sample_name}_trimmed_reads_fastqc_output" "$filtered_reads_1" "$filtered_reads_2"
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
        --report-zero-counts --paired "$filtered_reads_1" "$filtered_reads_2"
else
    echo "Kraken report already exists."
fi

# Generate Krona plot (optional)
# if [ ! -f "${output_dir}/krona_plot.html" ]; then
#     echo "Generating Krona plot..."
#     ktImportTaxonomy -o "${output_dir}/krona_plot.html" "$kraken_report"
# fi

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
rm -f "$bam_output" "$unmapped_reads_1" "$unmapped_reads_2" "$aligned_reads_sam" "$aligned_reads_fastq" "$trimmed_reads_1" "$trimmed_reads_2" "$filtered_reads_1" "$filtered_reads_2"

echo "Pipeline completed successfully."
