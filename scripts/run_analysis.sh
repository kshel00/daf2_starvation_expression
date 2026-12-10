#!/bin/bash

#SBATCH --job-name=daf2_expression
#SBATCH --account=bioe610-mon
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=slurm-%j.out

set -e

# Run gene expression analysis
Rscript scripts/analyze_expression.R "$@"