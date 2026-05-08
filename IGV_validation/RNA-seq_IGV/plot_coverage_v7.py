"""Script to plot the coverage of the samples reads mapped the reference genomes in a single plot.
This version differ from th v6 in the plotting, now each subplot maintains its own coverage scale in the y-axis. 
Also, it checks if the .png plot of the reference genome used already exists.
 """



import os
import pysam
import numpy as np
import matplotlib.pyplot as plt
import math

# Function to convert SAM to BAM, sort, and index it
def convert_sam_to_bam(sam_file, bam_file):
    sorted_bam_file = bam_file.replace(".bam", ".sorted.bam")
    if os.path.exists(sorted_bam_file):
        print(f"Sorted BAM file already exists: {sorted_bam_file}")
        return sorted_bam_file

    with pysam.AlignmentFile(sam_file, "r") as samfile:
        with pysam.AlignmentFile(bam_file, "wb", header=samfile.header) as bamfile_out:
            for read in samfile:
                bamfile_out.write(read)

    # Sort the BAM file
    pysam.sort("-o", sorted_bam_file, bam_file)

    # Index the sorted BAM file
    pysam.index(sorted_bam_file)
    return sorted_bam_file

# Function to calculate coverage depth from BAM file
def calculate_coverage(sorted_bam_file):
    samfile = pysam.AlignmentFile(sorted_bam_file, "rb")
    reference_lengths = samfile.lengths
    coverage = np.zeros(sum(reference_lengths))

    for pileupcolumn in samfile.pileup():
        coverage[pileupcolumn.reference_pos] = pileupcolumn.nsegments
    samfile.close()
    return coverage

# Function to plot coverage for multiple samples as subplots in a single figure for each reference genome
def plot_coverage_subplots(coverages, reference_genome, output_dir):
    num_samples = len(coverages)
    num_rows = 8  # Number of rows for subplots
    num_cols = math.ceil(num_samples / num_rows)  # Number of columns for subplots

    fig, axs = plt.subplots(num_rows, num_cols, figsize=(5 * num_cols, 20), sharex=True)

    for i, (sample_name, coverage) in enumerate(coverages.items()):
        row = i // num_cols
        col = i % num_cols
        axs[row, col].plot(coverage)
        axs[row, col].set_title(f"Coverage Plot for Sample: {sample_name}")
        axs[row, col].set_xlabel("Genomic Position")
        axs[row, col].set_ylabel("Coverage Depth")
        axs[row, col].set_ylim(0, np.max(coverage) * 1.1)  # Set y-axis limit based on the maximum coverage in each subplot

    # Hide any unused subplots
    for j in range(len(coverages), num_rows * num_cols):
        row = j // num_cols
        col = j % num_cols
        fig.delaxes(axs[row, col])

    plt.tight_layout()
    output_file = os.path.join(output_dir, f"coverage_plot_{reference_genome}.png")
    plt.savefig(output_file)
    plt.close()

# Path to the mapping_output directory and output directory for coverage plots
mapping_output_dir = "mapping_output"
output_dir = "coverage_plots_65_samples"

# Create the output directory if it doesn't exist
os.makedirs(output_dir, exist_ok=True)

# Get a list of reference genomes that already have .png files in the output directory
existing_png_files = [filename.replace("coverage_plot_", "").replace(".png", "") for filename in os.listdir(output_dir) if filename.endswith(".png")]

# Dictionary to store coverage data grouped by reference genome
reference_coverage = {}

# Loop through each sample (directory)
for directory_name in os.listdir(mapping_output_dir):
    directory_path = os.path.join(mapping_output_dir, directory_name)
    sam_files = [file for file in os.listdir(directory_path) if file.endswith(".sam")]

    # Process each SAM file within the directory
    for sam_file in sam_files:
        sam_file_path = os.path.join(directory_path, sam_file)
        bam_file = os.path.join(directory_path, sam_file.replace(".sam", ".bam"))

        genus_name = sam_file.split('_')[0]
        species_name = sam_file.split('_')[1]
        reference_genome = f"{genus_name}_{species_name}"
        sample_name = directory_name

        if reference_genome not in existing_png_files and os.path.exists(sam_file_path):
            sorted_bam_file = convert_sam_to_bam(sam_file_path, bam_file)
            coverage = calculate_coverage(sorted_bam_file)

            if reference_genome not in reference_coverage:
                reference_coverage[reference_genome] = {}

            reference_coverage[reference_genome][sample_name] = coverage
        elif not os.path.exists(sam_file_path):
            print(f"SAM file not found: {sam_file_path}")

# Plot coverage for each reference genome containing subplots for each sample
for reference_genome, coverages in reference_coverage.items():
    plot_coverage_subplots(coverages, reference_genome, output_dir)

