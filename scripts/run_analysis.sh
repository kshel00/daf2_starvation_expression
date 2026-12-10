#!/bin/bash

#SBATCH --job-name=daf2_expression
#SBATCH --account=bioe610
#SBATCH --partition=compute
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=slurm-%j.out

set -e

# Load and activate Conda environment
module load miniconda3/20260319
conda activate daf2_expression

# Run gene expression analysis
Rscript scripts/analyze_expression.R "$@"