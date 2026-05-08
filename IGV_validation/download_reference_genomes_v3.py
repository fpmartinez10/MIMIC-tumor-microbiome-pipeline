import os
import ftplib
import subprocess

# Helper function to decompress gzipped files
def decompress_gz_file(file_path):
	subprocess.run(["gunzip", file_path])

# Function to fetch genome URL from NCBI FTP
def fetch_genome_url_from_ftp(bacteria_name):
	base_ftp_url = "ftp.ncbi.nih.gov"

	# Split the bacteria name by underscore and use the first part for directory path
	bacteria_species_parts = bacteria_name.split("_")[0:2]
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
						ftp.quit()
						return f"ftp://{base_ftp_url}{base_ftp_dir}{directory}/{file}", directory
				ftp.cwd("..")
			except ftplib.error_perm:
				continue
	except Exception as e:
		print(f"Error accessing FTP for {bacteria_name}: {e}")
		return None, None

	return None, None

# Function to download reference genomes
def download_reference_genomes(detected_bacteria, output_dir):
	for bacteria in detected_bacteria:
		bacteria_name = bacteria.replace(' ', '_')
		url, strain = fetch_genome_url_from_ftp(bacteria_name)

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

# Example usage
detected_bacteria = [
    "Sphingomonas ginsenosidimutans",
    "Unknown species",
    "Methylobacterium sp002778835",
    "Leptotrichia wadei",
    "Porphyromonas pasteri",
    "Bradyrhizobium sp003020075",
    "Cutibacterium acnes",
    "Bradyrhizobium sp000015165",
    "TM7x sp900555885",
    "Pseudomonas_B luteola"
]


output_dir = "reference_genomes"

if not os.path.exists(output_dir):
	os.makedirs(output_dir)

download_reference_genomes(detected_bacteria, output_dir)

