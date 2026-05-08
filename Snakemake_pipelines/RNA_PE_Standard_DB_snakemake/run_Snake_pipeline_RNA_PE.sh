#!/bin/bash
#SBATCH --job-name=snakemake_pipeline
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=f.perezmartinez@prinsesmaximacentrum.nl

# Activate the conda environment
source /hpc/pmc_kester/fperezmartinez/miniconda3/bin/activate kraken_env

# Unlocking Snakemake directory
echo "Unlocking Snakemake directory for RNA_PE_snakemake_pipeline_Standard_DB.Snakefile..."
snakemake --unlock -s "RNA_PE_snakemake_pipeline_Standard_DB.Snakefile"

# Running Snakemake
echo "Running Snakemake with RNA_PE_snakemake_pipeline_Standard_DB.Snakefile..."
snakemake --cores $SLURM_CPUS_PER_TASK -s "RNA_PE_snakemake_pipeline_Standard_DB.Snakefile" \
          --cluster-config cluster.yaml \
          --use-conda \
          --jobs 65 \
          --latency-wait 60 \
          --cluster "sbatch --time={cluster.time} --mem={cluster.mem} --cpus-per-task={cluster.cores} --nodes={cluster.nodes} --output=logs/{rule}.{wildcards}.out --error=logs/{rule}.{wildcards}.err"

