# Snakefile that runs a Kraken2 pipeline on a single RNA sample.
# The process goes like this:
#       1 - Mapping to GrCH38 human genome to decompress the CRAM file into a SAM file
#       2 - Extract the unmapped reads (non-human reads)
#       3 - Mapping to CHM13 human genome (a filter to exclude any other human reads)
#       4 - Extract the unmapped reads (non-human reads)
#       5 - Adapter trimming (using Trimmomatic)
#       6 - Quality filtering (removing reads shorter than 50 bp and reads with a Phred score below 10
#       7 - Kraken2 with Standard as Database (or any other DB, as UHGG catalog), obtained from
#            https://benlangmead.github.io/aws-indexes/k2
#       8 - Bracken2 on the results to correct Kraken2 errors

# Author: Felipe Perez Martinez
# Date: 16/07/2024

import os
import logging
configfile: "config2.yaml"
SAMPLES = config["samples"]
logging.basicConfig(filename='snakemake.log', level=logging.INFO)


# Rule to create all necessary output directories
rule all:
    input:
        expand("/hpc/pmc_kester/fperezmartinez/DNA_Kraken_Standard_DB/{sample}_DNA_Standard_DB/{sample}__StandardDB_bracken_restrictive_trimmed_report.txt", sample=SAMPLES)

# Rule to convert CRAM to BAM
rule convert_cram_to_bam:
    input:
        ref_genome = "/hpc/pmc_kester/MIMIC/references/Homo_sapiens_assembly38.fasta",
        cram_file = lambda wildcards: f"/hpc/pmc_kester/MIMIC/WGS/{wildcards.sample}_WGS.cram"
    output:
        bam_output = "/hpc/pmc_kester/fperezmartinez/DNA_Kraken_Standard_DB/{sample}_DNA_Standard_DB/GRCh38_{sample}.bam"
#    resources:
#        mem_mb=60000,  # 128 GB of memory
#        disk_mb=60000,  # 50 GB of disk space        
#        tmpdir =  lambda wildcards: f"/hpc/pmc_kester/fperezmartinez/DNA_Kraken_Standard_DB_tmpdir/{wildcards.sample}_DNA_Standard_DB/"
    shell:
        """
        samtools view -b -T {input.ref_genome} {input.cram_file} -o {output.bam_output}
        """

# Rule to extract unmapped reads
rule extract_unmapped_reads:
    input:
        bam_file = rules.convert_cram_to_bam.output.bam_output
    output:
        unmapped_reads_1 = "/hpc/pmc_kester/fperezmartinez/DNA_Kraken_Standard_DB/{sample}_DNA_Standard_DB/{sample}_unmapped_reads_1.fastq",
        unmapped_reads_2 = "/hpc/pmc_kester/fperezmartinez/DNA_Kraken_Standard_DB/{sample}_DNA_Standard_DB/{sample}_unmapped_reads_2.fastq"
    shell:
        """
        samtools fastq -@ 2 -f 12 -N -1 {output.unmapped_reads_1} -2 {output.unmapped_reads_2} -0 /dev/null -s /dev/null -n {input.bam_file}
        
        if [ -s {output.unmapped_reads_1} ] && [ -s {output.unmapped_reads_2} ]; then
            rm {input.bam_file}
        else
            echo "Error: Unmapped reads extraction failed. BAM file not removed."
            exit 1
        fi
        """
# Rule to map unmapped reads
rule map_unmapped_reads:
    input:
        unmapped_reads_1 = rules.extract_unmapped_reads.output.unmapped_reads_1,
        unmapped_reads_2 = rules.extract_unmapped_reads.output.unmapped_reads_2
    output:
        aligned_reads_sam = "/hpc/pmc_kester/fperezmartinez/DNA_Kraken_Standard_DB/{sample}_DNA_Standard_DB/CHM13_{sample}_aligned_reads.sam",
        aligned_reads_fastq = "/hpc/pmc_kester/fperezmartinez/DNA_Kraken_Standard_DB/{sample}_DNA_Standard_DB/CHM13_unmapped_reads_{sample}.fastq"
    shell:
        """
        bowtie2 -p 4 -x /hpc/pmc_kester/fperezmartinez/CHM13v2_reference_genome/chm13v2.0 -1 {input.unmapped_reads_1} -2 {input.unmapped_reads_2} | \
        samtools view -Sb - | \
        tee {output.aligned_reads_sam} | \
        samtools fastq -@ 2 -N - > {output.aligned_reads_fastq}
        """

# Rule to convert SAM to sorted BAM
rule convert_sam_to_sorted_bam:
    input:
        aligned_reads_sam = rules.map_unmapped_reads.output.aligned_reads_sam
    output:
        CHM13_aligned_reads_sorted_bam = "/hpc/pmc_kester/fperezmartinez/DNA_Kraken_Standard_DB/{sample}_DNA_Standard_DB/CHM13_{sample}_aligned_reads.sorted.bam"
    shell:
        """
        samtools view -@ 4 -bS {input.aligned_reads_sam} | \
        samtools sort -@ 4 -o {output.CHM13_aligned_reads_sorted_bam}
        samtools index {output.CHM13_aligned_reads_sorted_bam}
        """

# Rule to extract unmapped reads from BAM
rule extract_unmapped_from_bam:
    input:
        CHM13_aligned_reads_sorted_bam = rules.convert_sam_to_sorted_bam.output.CHM13_aligned_reads_sorted_bam
    output:
        unmapped_reads_1 = "/hpc/pmc_kester/fperezmartinez/DNA_Kraken_Standard_DB/{sample}_DNA_Standard_DB/{sample}_DNA_Snakemake/CHM13_{sample}_unmapped_reads_1.fastq",
        unmapped_reads_2 = "/hpc/pmc_kester/fperezmartinez/DNA_Kraken_Standard_DB/{sample}_DNA_Standard_DB/{sample}_DNA_Snakemake/CHM13_{sample}_unmapped_reads_2.fastq"
    shell:
        """
        samtools fastq -@ 2 -N -f 4 {input.CHM13_aligned_reads_sorted_bam} -1 {output.unmapped_reads_1} -2 {output.unmapped_reads_2}
        """

# Rule to run Trimmomatic
rule run_trimmomatic:
    input:
        CHM13_unmapped_reads_1 = rules.extract_unmapped_from_bam.output.unmapped_reads_1,
        CHM13_unmapped_reads_2 = rules.extract_unmapped_from_bam.output.unmapped_reads_2
    output:
        trimmed_paired_reads_1 = "/hpc/pmc_kester/fperezmartinez/DNA_Kraken_Standard_DB/{sample}_DNA_Standard_DB/{sample}_DNA_Snakemake/CHM13_unmapped_reads_{sample}_restrictive_trimmed_1_paired.fastq",
        trimmed_unpaired_reads_1 = "/hpc/pmc_kester/fperezmartinez/DNA_Kraken_Standard_DB/{sample}_DNA_Standard_DB/{sample}_DNA_Snakemake/CHM13_unmapped_reads_{sample}_restrictive_trimmed_1_unpaired.fastq",
        trimmed_paired_reads_2 = "/hpc/pmc_kester/fperezmartinez/DNA_Kraken_Standard_DB/{sample}_DNA_Standard_DB/{sample}_DNA_Snakemake/CHM13_unmapped_reads_{sample}_restrictive_trimmed_2_paired.fastq",
        trimmed_unpaired_reads_2 = "/hpc/pmc_kester/fperezmartinez/DNA_Kraken_Standard_DB/{sample}_DNA_Standard_DB/{sample}_DNA_Snakemake/CHM13_unmapped_reads_{sample}_restrictive_trimmed_2_unpaired_.fastq"
    shell:
        """
        java -jar /hpc/pmc_kester/fperezmartinez/miniconda3/envs/kraken_env/share/trimmomatic-0.39-2/trimmomatic.jar \
        PE -phred33 \
        {input.CHM13_unmapped_reads_1} {input.CHM13_unmapped_reads_2} \
        {output.trimmed_paired_reads_1} {output.trimmed_unpaired_reads_1} {output.trimmed_paired_reads_2} {output.trimmed_unpaired_reads_2} \
        ILLUMINACLIP:/hpc/pmc_kester/fperezmartinez/miniconda3/envs/kraken_env/share/trimmomatic-0.39-2/adapters/TruSeq3-PE-3.fa:2:30:7 MINLEN:28
        """

# Rule to run FastQC quality filter
rule run_fastqc_quality_filter:
    input:
        trimmed_paired_reads_1 = rules.run_trimmomatic.output.trimmed_paired_reads_1,
        trimmed_paired_reads_2 = rules.run_trimmomatic.output.trimmed_paired_reads_2
    output:
        filtered_reads_1 ="/hpc/pmc_kester/fperezmartinez/DNA_Kraken_Standard_DB/{sample}_DNA_Standard_DB/{sample}_restrictive_trimmed_1_filtered.fastq",
        filtered_reads_2 = "/hpc/pmc_kester/fperezmartinez/DNA_Kraken_Standard_DB/{sample}_DNA_Standard_DB/{sample}_restrictive_trimmed_2_filtered.fastq"
    shell:
        """
        fastq_quality_filter -q 15 -p 50 -i {input.trimmed_paired_reads_1} -o {output.filtered_reads_1}
        fastq_quality_filter -q 15 -p 50 -i {input.trimmed_paired_reads_2} -o {output.filtered_reads_2}
        """

# Rule to run FastQC
rule run_fastqc:
    input:
        filtered_reads_1 = rules.run_fastqc_quality_filter.output.filtered_reads_1,
        filtered_reads_2 = rules.run_fastqc_quality_filter.output.filtered_reads_2
    output:
        fastqc_output = directory("/hpc/pmc_kester/fperezmartinez/DNA_Kraken_Standard_DB/{sample}_DNA_Standard_DB/{sample}_restrictive_trimmed_reads_fastqc_output")
    shell:
        """
        mkdir -p {output.fastqc_output}
        fastqc -o {output.fastqc_output} {input.filtered_reads_1} {input.filtered_reads_2}
        """

# Rule to run Kraken2
rule run_kraken2:
    input:
        filtered_reads_1 = rules.run_fastqc_quality_filter.output.filtered_reads_1,
        filtered_reads_2 = rules.run_fastqc_quality_filter.output.filtered_reads_2 
    output:
        kraken_output = "/hpc/pmc_kester/fperezmartinez/DNA_Kraken_Standard_DB/{sample}_DNA_Standard_DB/{sample}__StandardDB_kraken_restrictive_trimmed_output.txt",
        kraken_report = "/hpc/pmc_kester/fperezmartinez/DNA_Kraken_Standard_DB/{sample}_DNA_Standard_DB/{sample}__StandardDB_kraken_restrictive_trimmed_report.txt"
    shell:
        """
        kraken2 --db /hpc/pmc_kester/fperezmartinez/Standard_DB_Kraken --threads 8 --output {output.kraken_output} --report {output.kraken_report} --paired {input.filtered_reads_1} {input.filtered_reads_2}
        """

# Rule to run Bracken
rule run_bracken:
    input:
        kraken_report = rules.run_kraken2.output.kraken_report
    output:
        bracken_report = "/hpc/pmc_kester/fperezmartinez/DNA_Kraken_Standard_DB/{sample}_DNA_Standard_DB/{sample}__StandardDB_bracken_restrictive_trimmed_report.txt"
    shell:
        """
        bracken -d /hpc/pmc_kester/fperezmartinez/Standard_DB_Kraken -i {input.kraken_report} -o {output.bracken_report} -l S
        """

