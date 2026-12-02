#!/bin/bash
#SBATCH --job-name=lr-sv
#SBATCH --partition=caseyg21
#SBATCH --time=7-00:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --output=lr-sv-%j.out
#SBATCH --error=lr-sv-%j.err

# Nextflow leader: it only coordinates, every step runs as its own Slurm job.
# Usage (from the pipeline folder):
#   sbatch run_pipeline.sbatch                                   # uses samples.tsv and nextflow.config
#   sbatch run_pipeline.sbatch --samplesheet other.tsv --cohort trio1 --outdir results_trio1
module load biology
module load nextflow
export NXF_OPTS="-Xms500M -Xmx4G"

nextflow run main.nf -resume -work-dir /scratch/users/ruperez/nf-work/longread_sv "$@"
