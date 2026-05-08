#!/bin/bash
#SBATCH -t 12:00:00  # Reduced time as a potential optimization
#SBATCH --mem=30G  # Adjusted memory to be more efficient
#SBATCH --nodes=1  # Reduced nodes, assuming enough CPU cores per node
#SBATCH --ntasks=4  # Allocate sufficient tasks for parallel operations
#SBATCH -o v4_pipe.log
#SBATCH -e v4_pipe.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl #Email to which notifications will be sent

# Activate the conda environment
source /hpc/pmc_kester/fperezmartinez/miniconda3/bin/activate kraken_env

# Define the CRAM sample name variable
cram_sample_name="PMLBM000BIF_PMCRZ214LPN"

# Create a directory to store the analysis outputs
output_dir="${cram_sample_name}_analysis_pair_v4"
mkdir -p "$output_dir"

# Define additional output file paths
bam_output="${output_dir}/GRCh38_${cram_sample_name}.bam"
unmapped_reads_1="${output_dir}/${cram_sample_name}_unmapped_reads_1.fastq"
unmapped_reads_2="${output_dir}/${cram_sample_name}_unmapped_reads_2.fastq"
aligned_reads_sam="${output_dir}/CHM13_${cram_sample_name}_aligned_reads.sam"
aligned_reads_fastq="${output_dir}/CHM13_unmapped_reads_${cram_sample_name}.fastq"

# Define output braken file name
output_braken_file="${output_dir}/${cram_sample_name}_bracken_report.txt"
# REMEMBER to manually change the Braken taxonomy level (S for Species, G for Genus...)


# Convert CRAM to BAM and extract unmapped reads if BAM file does not exist
if [ ! -f "$bam_output" ]; then
    echo "Converting CRAM to BAM and extracting unmapped reads..."
    samtools view -b -T ../MIMIC/references/ref_genome_GRCh38_gencode_v31_CTAT_lib_Oct012019.fa ../MIMIC/RNAseq/${cram_sample_name}_RNA-Seq.cram | \
    tee "$bam_output" | \
    samtools fastq -@ 2 -f 4 -N -1 "$unmapped_reads_1" -2 "$unmapped_reads_2" -0 /dev/null -s /dev/null -n -
else
    echo "BAM and unmapped reads files already exist: $bam_output"
fi

# Map the paired-end unmapped reads to the CHM13 reference genome using Bowtie2 if FASTQ file does not exist
if [ ! -f "$aligned_reads_fastq" ]; then
    echo "Mapping paired-end unmapped reads to CHM13 reference genome..."
    bowtie2 -p 4 -x CHM13v2_reference_genome/chm13v2.0 -1 "$unmapped_reads_1" -2 "$unmapped_reads_2" | \
    samtools view -Sb - | \
    tee "$aligned_reads_sam" | \
    samtools fastq -@ 2 -N - > "$aligned_reads_fastq"
else
    echo "FASTQ file already exists: $aligned_reads_fastq"
fi

# Remove unnecessary files from CODE2's cleanup step
#rm "$bam_output"
#rm "$aligned_reads_sam"


# Count the number of reads in the FastQ file
read_count=$(grep -c '^@' "${aligned_reads_fastq}")
# Print the number of reads
echo "Number of reads in the FastQ file: $read_count"




# Convert SAM to BAM if SAM file exists and BAM does not exist
if [ -f "$aligned_reads_sam" ]; then
    echo "Converting SAM to BAM..."
    samtools view -@ 4 -bS "$aligned_reads_sam" > "${aligned_reads_sam%.sam}.bam"
    samtools sort -@ 4 -o "${aligned_reads_sam%.sam}.sorted.bam" "${aligned_reads_sam%.sam}.bam"
    samtools index "${aligned_reads_sam%.sam}.sorted.bam"
else
    echo "$aligned_reads_sam not found, exiting"
    exit 1 
fi

# Extract unmapped reads from BAM if BAM file exists
if [ -f "${aligned_reads_sam%.sam}.sorted.bam" ]; then
    echo "Extracting unmapped reads from BAM..."
    samtools fastq -@ 2 -N -f 4 "${aligned_reads_sam%.sam}.sorted.bam" \
    -1 "${aligned_reads_sam%.sam}.unmapped_1.fastq" \
    -2 "${aligned_reads_sam%.sam}.unmapped_2.fastq"
fi

# Run Trimmomatic on the extracted unmapped reads
if [ -f "${aligned_reads_sam%.sam}.unmapped_1.fastq" ] && [ -f "${aligned_reads_sam%.sam}.unmapped_2.fastq" ]; then
    # Run Trimmomatic
    java -jar miniconda3/envs/kraken_env/share/trimmomatic-0.39-2/trimmomatic.jar \
        PE \
        -phred33 \
        -trimlog "${output_dir}/trimlog.txt" \
        "${aligned_reads_sam%.sam}.unmapped_1.fastq" \
        "${aligned_reads_sam%.sam}.unmapped_2.fastq" \
        "${output_dir}/CHM13_unmapped_reads_${cram_sample_name}.trimmed_1.fastq" \
        "${output_dir}/CHM13_unmapped_reads_${cram_sample_name}.trimmed_1_unpaired.fastq" \
        "${output_dir}/CHM13_unmapped_reads_${cram_sample_name}.trimmed_2.fastq" \
        "${output_dir}/CHM13_unmapped_reads_${cram_sample_name}.trimmed_2_unpaired.fastq" \
        ILLUMINACLIP:miniconda3/envs/kraken_env/share/trimmomatic-0.39-2/adapters/TruSeq3-PE.fa:2:30:10 \
        LEADING:3 \
        TRAILING:3 \
        SLIDINGWINDOW:4:15 \
        MINLEN:36
else
    echo "Error: Unmapped reads files not found or extraction failed."
fi



# Make directory for the FastQC output
mkdir -p "${output_dir}/${cram_sample_name}_CHM13_unmapped_reads_trimmed_fastqc_output"


# Define paths to trimmed output files
trimmed_reads_1="${output_dir}/CHM13_unmapped_reads_${cram_sample_name}.trimmed_1.fastq"
trimmed_reads_2="${output_dir}/CHM13_unmapped_reads_${cram_sample_name}.trimmed_2.fastq"

# Run FastQC with a quality filter on trimmed paired-end reads
fastq_quality_filter -q 15 -p 50 -i "$trimmed_reads_1" > "${output_dir}/${cram_sample_name}_trimmed_1_filtered.fastq"
fastq_quality_filter -q 15 -p 50 -i "$trimmed_reads_2" > "${output_dir}/${cram_sample_name}_trimmed_2_filtered.fastq"

# Run FastQC on the filtered trimmed reads
fastqc -o "${output_dir}/${cram_sample_name}_trimmed_reads_fastqc_output" "${output_dir}/${cram_sample_name}_trimmed_1_filtered.fastq" "${output_dir}/${cram_sample_name}_trimmed_2_filtered.fastq"


# Define paths to filtered trimmed output files
filtered_reads_1="${output_dir}/${cram_sample_name}_trimmed_1_filtered.fastq"
filtered_reads_2="${output_dir}/${cram_sample_name}_trimmed_2_filtered.fastq"

# Run Kraken 2 with the pre-built database of UHGG catalog in pair-end mode
kraken2 --db /hpc/pmc_kester/fperezmartinez/kraken2_db_uhgg_v2 --threads 15 \
    --output "${output_dir}/${cram_sample_name}_kraken_output.txt" \
    --report "${output_dir}/${cram_sample_name}_kraken_report.txt" \
    --report-zero-counts \
    --paired \
    "${filtered_reads_1}" \
    "${filtered_reads_2}"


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
#rm "${output_dir}/CHM13_unmapped_reads_${cram_sample_name}.fastq"
