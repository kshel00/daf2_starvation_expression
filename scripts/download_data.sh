#!/bin/bash

# Download processed RNA-seq data from NCBI GEO
# Accession: GSE178170

set -euo pipefail

# Create data directory if it does not exist
mkdir -p data

# Download compressed CSV file
curl -L --fail -o data/GSE178170_RNAseq_1_CPMs_forGEO.csv.gz \
    https://ftp.ncbi.nlm.nih.gov/geo/series/GSE178nnn/GSE178170/suppl/GSE178170_RNAseq_1_CPMs_forGEO.csv.gz

# Decompress the CSV file
gunzip -kf data/GSE178170_RNAseq_1_CPMs_forGEO.csv.gz

# Inspect downloaded dataset
head -n 5 data/GSE178170_RNAseq_1_CPMs_forGEO.csv
wc -l data/GSE178170_RNAseq_1_CPMs_forGEO.csv