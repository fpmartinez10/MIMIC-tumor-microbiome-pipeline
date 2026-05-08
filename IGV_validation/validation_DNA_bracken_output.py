import os
import subprocess
import pandas as pd
import ftplib

# Step 1: Parse Bracken output to get the list of detected bacteria across all samples ##########
def parse_bracken_output(bracken_output_path):
    bracken_df = pd.read_csv(bracken_output_path, sep='\t')
    detected_bacteria = bracken_df['name'].unique().tolist()
    sample_columns = [col for col in bracken_df.columns if '_num' in col]
    return detected_bacteria, sample_columns

# Step 2: Download reference genomes ############################################################
# Helper function to decompress gzipped files
def decompress_gz_file(file_path):
    subprocess.run(["gunzip", file_path])

# Function to fetch genome URL from NCBI FTP
def fetch_genome_url_from_ftp(detected_bacteria, local_directory):
    base_ftp_url = "ftp.ncbi.nih.gov"

    # Split the bacteria name by underscore and use the first part for directory path
    bacteria_species_parts = detected_bacteria.split("_")[0:2]
    bacteria_species = "_".join(bacteria_species_parts)
    base_ftp_dir = f"/genomes/refseq/bacteria/{bacteria_species}/representative/"

    try:
        ftp = ftplib.FTP(base_ftp_url)
        ftp.login()
        ftp.cwd(base_ftp_dir)
        # List directories and files
        directories = ftp.nlst()

        for directory in directories:
            try:
                ftp.cwd(directory)
                files = ftp.nlst()
                for file in files:
                    if file.endswith("_genomic.fna.gz"):
                        local_file_path = os.path.join(local_directory, file)
                        if os.path.exists(local_file_path):
                            print(f"File {local_file_path} already exists. Skipping download.")
                            ftp.quit()
                            return None, directory
                        else:
                            ftp.quit()
                            return f"ftp://{base_ftp_url}{base_ftp_dir}{directory}/{file}", directory
                ftp.cwd("..")
            except ftplib.error_perm:
                continue
    except Exception as e:
        print(f"Error accessing FTP for {detected_bacteria}: {e}")
        return None, None

    return None, None

# Function to download reference genomes
def download_reference_genomes(detected_bacteria, output_dir):
    for bacteria in detected_bacteria:
        bacteria_name = bacteria.replace(' ', '_')
        url, strain = fetch_genome_url_from_ftp(bacteria_name, output_dir)

        if url and strain:
            ref_genome_path = os.path.join(output_dir, f"{bacteria_name}_{strain}.fasta.gz")
            # Check if the genome file already exists
            if not os.path.exists(ref_genome_path.replace('.gz', '')):
                # Download the genome
                subprocess.run(["wget", "-O", ref_genome_path, url])
                decompress_gz_file(ref_genome_path)
            else:
                print(f"Genome for {bacteria_name} (strain {strain}) already exists. Skipping download.")
        else:
            print(f"No genome URL found for {bacteria_name}.")

# Step 3: Map DNA Pair-End reads to reference genomes ##########################################################
# Function to map DNA reads to reference genomes using Bowtie2
def map_reads_to_genomes(reads_dir, reference_genomes_dir, output_dir):
    # List directories in reads_dir
    sample_dirs = [d for d in os.listdir(reads_dir) if os.path.isdir(os.path.join(reads_dir, d))]

    for sample_dir in sample_dirs:
        sample_id = sample_dir.replace("_DNA_analysis_pair", "")  # Get the sample id from the subdirectory's names
        reads_path1 = os.path.join(reads_dir, sample_dir, f"{sample_id}_trimmed_1_filtered.fastq")
        reads_path2 = os.path.join(reads_dir, sample_dir, f"{sample_id}_trimmed_2_filtered.fastq")
        sample_output_dir = os.path.join(output_dir, sample_id)
        os.makedirs(sample_output_dir, exist_ok=True)

        print(f"Processing sample: {sample_id}")
        print(f"Reads path: {reads_path1}")
        print(f"Reads path: {reads_path2}")
        print(f"Sample output directory: {sample_output_dir}")

        fasta_files = [f for f in os.listdir(reference_genomes_dir) if f.endswith(".fasta")]

        for ref_genome in fasta_files:
            ref_genome_path = os.path.join(reference_genomes_dir, ref_genome)
            index_prefix = ref_genome_path  # Bowtie2 uses this prefix for index files

            # Check if Bowtie2 index already exists
            index_files = [f"{index_prefix}.{i}.bt2" for i in range(1, 5)] + [f"{index_prefix}.rev.{i}.bt2" for i in range(1, 3)]
            print(f"Reference genome: {ref_genome}")
            print(f"Reference genome path: {ref_genome_path}")
            print(f"Bowtie2 index files: {index_files}")

            if not all(os.path.exists(file) for file in index_files):
                print(f"Building Bowtie2 index for {ref_genome}")
                subprocess.run(["bowtie2-build", ref_genome_path, index_prefix])
            else:
                print(f"Bowtie2 index for {ref_genome} already exists. Skipping index building.")

            output_sam = os.path.join(sample_output_dir, f"{ref_genome}.sam")
            print(f"Output SAM file: {output_sam}")

            # Check if the SAM output file already exists
            if not os.path.exists(output_sam):
                print(f"Mapping reads for sample {sample_id} to {ref_genome}")
                subprocess.run(["bowtie2", "-x", index_prefix, "-1", reads_path1, "-2", reads_path2, "-S", output_sam])
            else:
                print(f"Output SAM file {output_sam} already exists. Skipping mapping.")

        # Check for missing .fasta files when index files exist
        index_file_patterns = [".1.bt2", ".2.bt2", ".3.bt2", ".4.bt2", ".rev.1.bt2", ".rev.2.bt2"]
        for index_file in os.listdir(reference_genomes_dir):
            if any(index_file.endswith(pattern) for pattern in index_file_patterns):
                fasta_file = index_file.rsplit('.', 2)[0] + '.fasta'
                if not os.path.exists(os.path.join(reference_genomes_dir, fasta_file)):
                    print(f"Error: Index files exist for {index_file.rsplit('.', 2)[0]} but the .fasta file is missing.")

# Step 4: Analyze the mapping results ########################################################
def analyze_mapping_results(output_dir):
    mapping_results = {}
    for sample in os.listdir(output_dir):
        sample_dir = os.path.join(output_dir, sample)
        sample_results = {}
        for sam_file in os.listdir(sample_dir):
            if sam_file.endswith('.sam'):
                bam_path = os.path.join(sample_dir, sam_file.replace('.sam', '.sorted.bam'))
                if os.path.exists(bam_path):
                    print(f"Sorted BAM file {bam_path} already exists. Skipping conversion and sorting.")
                    continue

                sam_path = os.path.join(sample_dir, sam_file)
                bam_path_unsorted = sam_path.replace('.sam', '.bam')
                subprocess.run(["samtools", "view", "-S", "-b", "-o", bam_path_unsorted, sam_path])
                subprocess.run(["samtools", "sort", "-o", bam_path, bam_path_unsorted])
                subprocess.run(["samtools", "index", bam_path])
                result = subprocess.run(["samtools", "flagstat", bam_path], capture_output=True, text=True)
                sample_results[sam_file] = result.stdout

        mapping_results[sample] = sample_results
    return mapping_results

# Main function to run the validation pipeline
def main(bracken_output_path, reads_dir, reference_genomes_dir, output_dir):
    #detected_bacteria, sample_columns = parse_bracken_output(bracken_output_path)
    #download_reference_genomes(detected_bacteria, reference_genomes_dir)
    map_reads_to_genomes(reads_dir, reference_genomes_dir, output_dir)
    mapping_results = analyze_mapping_results(output_dir)
    return mapping_results

# Example usage
bracken_output_path = "PMLBM000KZJ_PMCRZ252ZYT_bracken_report.txt"  # bracken output with all the (species or genus) relative abundances
reads_dir = "DNA_pair_Species_level_kraken_pipeline_samples_outputs"  # directory with all the trimmed.fasta files obtained after the mapping to the human reference genome to remove any human read, and the adapter trimming and quality filtering
reference_genomes_dir = "reference_genomes"  # directory with the (bacteria) reference genomes
output_dir = "DNA_PE_top10_mapping_output"  # output directory with all the samples as directories containing the mapping results (sam, bam, sorted bams...)

if not os.path.exists(reference_genomes_dir):
    os.makedirs(reference_genomes_dir)
if not os.path.exists(output_dir):
    os.makedirs(output_dir)

validation_results = main(bracken_output_path, reads_dir, reference_genomes_dir, output_dir)
for sample, results in validation_results.items():
    print(f"Sample {sample}:\n")
    for key, value in results.items():
        print(f"{key}:\n{value}\n")

