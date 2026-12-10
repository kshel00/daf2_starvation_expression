# Effects of Early-Life Starvation on Gene Expression Responses to daf-2 Knockdown

## Project overview

BIOE 610 Final Project — Fall 2026  
Kristen Sheldon

This project explores how reduced insulin/insulin-like signaling during larval development influences adult gene expression in *Caenorhabditis elegans*, and whether this response differs depending on early-life starvation history.

## Research question

How does *daf-2* knockdown during larval development influence gene expression in adult *C. elegans*, and does this effect differ depending on whether the worms experienced early-life starvation?

## Dataset

Processed RNA-seq gene expression data were obtained from the NCBI Gene Expression Omnibus (GEO accession GSE178170).

https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE178170

The dataset contains counts per million (CPM) for 12,894 genes across four experimental conditions, with three biological replicates per condition.

## Reproducing the analysis

Run all commands from the root of the project directory.

### 1. Download and prepare the data

```bash
./scripts/download_data.sh
```

This script downloads and decompresses the processed RNA-seq dataset from NCBI GEO into the `data/` directory.