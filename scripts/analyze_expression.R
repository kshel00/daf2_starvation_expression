#!/usr/bin/env Rscript

# BIOE 610 Final Project - Kristen Sheldon, Fall 2026
# Analysis of gene expression responses to daf-2 knockdown and early-life starvation in C. elegans

# Load libraries
library(tidyverse)

# Import processed RNA-seq data
expression_data <- read_csv("data/GSE178170_RNAseq_1_CPMs_forGEO.csv")

# Inspect dataset
head(expression_data)
dim(expression_data)
colnames(expression_data)

# Reshape expression data from wide to long format
expression_long <- expression_data |>
    pivot_longer(
        cols = -gene,
        names_to = "sample",
        values_to = "CPM"
    )

# Inspect reshaped data
head(expression_long)
dim(expression_long)

# Separate sample names into experimental variables
expression_long <- expression_long |>
    separate(
        col = sample,
        into = c("starvation", "treatment", "replicate"),
        sep = "_"
    )

# Inspect separated data
head(expression_long)
dim(expression_long)

# Verify experimental groups
expression_long |>
    count(starvation, treatment, replicate)

# Check data quality
expression_long |>
    summarize(
        missing_CPM = sum(is.na(CPM)),
        zero_CPM = sum(CPM == 0, na.rm = TRUE),
        min_CPM = min(CPM, na.rm = TRUE),
        max_CPM = max(CPM, na.rm = TRUE)
    )

# Check for duplicate gene IDs in original dataset
sum(duplicated(expression_data$gene))

# Select first 100 genes for pipeline development
test_genes <- head(expression_data$gene, 100)

# Create test dataset
expression_test <- expression_long |>
    filter(gene %in% test_genes)

# Display test dataset
head(expression_test)
dim(expression_test)

# Calculate mean CPM across biological replicates
mean_expression <- expression_test |>
    group_by(gene, starvation, treatment) |>
    summarize(
        mean_CPM = mean(CPM),
        .groups = "drop"
    )

# Look at mean expression data
head(mean_expression)
dim(mean_expression)

# Check for 0 mean expression values, if any
mean_expression |>
    summarize(
        zero_mean_CPM = sum(mean_CPM == 0),
        min_mean_CPM = min(mean_CPM),
        max_mean_CPM = max(mean_CPM)
    )

# Reshape mean expression data for fold-change
expression_wide <- mean_expression |>
    pivot_wider(
        names_from = treatment,
        values_from = mean_CPM
    )

# Look at reshaped data
head(expression_wide)
dim(expression_wide)

# Calculate log2 fold change of daf-2 RNAi relative to control RNAi
fold_changes <- expression_wide |>
    mutate(
        log2FC = log2(daf2 / null)
    )

# Inspect fold changes
head(fold_changes)
dim(fold_changes)

# Reshape fold changes to compare starvation conditions
fold_change_comparison <- fold_changes |>
    select(gene, starvation, log2FC) |>
    pivot_wider(
        names_from = starvation,
        values_from = log2FC
    )

# Show fold-change comparison
head(fold_change_comparison)
dim(fold_change_comparison)

# Calculate difference in fold changes between starvation conditions
fold_change_comparison <- fold_change_comparison |>
    mutate(
        delta_log2FC = D8 - D1,
        abs_delta_log2FC = abs(delta_log2FC)
    )

# Display fold-change differences
head(fold_change_comparison)
dim(fold_change_comparison)

# Create results directory if it does not exist
dir.create("results", showWarnings = FALSE)

# Plot fold changes between starvation conditions

# Determine shared axis limits (so the graph doesn't look so weird)
axis_limit <- ceiling(max(abs(c(
    fold_change_comparison$D1,
    fold_change_comparison$D8
))))

# Plot fold changes between starvation conditions
scatter_plot <- ggplot(fold_change_comparison, aes(x = D8, y = D1)) +
    geom_hline(yintercept = 0, color = "grey80") +
    geom_vline(xintercept = 0, color = "grey80") +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    geom_point(alpha = 0.6, size = 1.5, color = "steelblue") +
    coord_equal(
        xlim = c(-axis_limit, axis_limit),
        ylim = c(-axis_limit, axis_limit)
    ) +
    labs(
        title = "Gene expression responses to daf-2 knockdown",
        x = "Log2 fold change (starved, D8)",
        y = "Log2 fold change (control, D1)"
    ) +
    theme_classic() +
    theme(
        plot.title = element_text(hjust = 0.5)
    )

# Save scatterplot
ggsave(
    "results/fold_change_scatter.svg",
    plot = scatter_plot,
    width = 7,
    height = 7
)