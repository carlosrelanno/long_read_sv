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
# Another reference (keeps its own -resume history, separate from the GRCh38 runs), from a folder of its own:
#   mkdir -p runs_chm13 && cd runs_chm13
#   sbatch --export=ALL,LRSV_DIR=$(realpath ..) ../run_pipeline.sbatch -profile chm13 --samplesheet ../samples_chm13.tsv ...
module load biology
module load nextflow
export NXF_OPTS="-Xms500M -Xmx4G"

LRSV_DIR=${LRSV_DIR:-$PWD}      # pipeline folder (default: the folder sbatch was run from)
nextflow run "$LRSV_DIR/main.nf" -resume -work-dir /scratch/users/ruperez/nf-work/longread_sv "$@"
