# Indicator Species Analysis: Individual Taxa / Species

This repository contains scripts and results for **indicator species analysis** using phyloseq data. The workflow identifies taxa associated with different treatments and niches, and visualizes the top indicator taxa per treatment.

## Overview

The analysis pipeline performs the following steps:

1. **Load phyloseq object and metadata**
2. **Extract OTU table and taxonomy information**
3. **Hybrid aggregation**: Use genus-level labels when available; otherwise, use family-level.
4. **Compute relative abundances** and filter rare taxa.
5. **Indicator Species Analysis (IndVal)** per treatment using `indicspecies`.
6. **Compute niche-level p-values** with Kruskal-Wallis tests.
7. **Select top 30 indicator taxa per treatment**.
8. **Visualize results** with bubble plots showing relative abundance and significance.

## Files

| File | Description |
|------|-------------|
| `indicator_species_analysis.R` | Main R script containing the analysis workflow. |
| `Top30_IndicatorTaxa_perTreatment.png` | Bubble plot of top 30 indicator taxa per treatment. |
| `indicator_values_summary.csv` | Table of IndVal statistics for all taxa and treatments. |
| `niche_kruskal_pvalues.csv` | Niche-level Kruskal-Wallis p-values for all taxa. |
| `bubbleplot_data_top30_taxa.csv` | Processed data used for plotting the top 30 indicator taxa. |

## Requirements

- R >= 4.0
- R packages:
  - `phyloseq`
  - `indicspecies`
  - `dplyr`
  - `tidyr`
  - `ggplot2`
  - `viridis`
  - `tibble`
  - `permute`
  - `purrr`
  - `forcats`

Install missing packages with:

```r
install.packages(c("dplyr","tidyr","ggplot2","viridis","tibble","purrr","forcats"))
BiocManager::install("phyloseq")
install.packages("indicspecies")
