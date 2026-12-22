# Huntington's disease RNA-seq explorer

A Shiny app for exploring RNA-seq from post-mortem prefrontal cortex: 20 people with Huntington's disease (HD) and 49 neurologically normal controls. Data: [GSE64810](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE64810).

Hosted version: https://shripushkar.shinyapps.io/mRNA-Seq-Shiny-Visualization/

## Run it

```r
install.packages(c("shiny", "bslib", "DT", "ggplot2", "ggbeeswarm"))
shiny::runApp()
```

The data loads on its own. To explore a different dataset, open **Use your own data** in the sidebar.

## Tabs

- **Samples:** column summary, full table, distributions by diagnosis
- **Counts:** filter genes by variance and detection, then view diagnostics, a clustered heatmap, and PCA on any of the first five components
- **Differential expression:** volcano plot, downloadable table, p-value and fold-change histograms
- **Single gene:** expression by any sample variable as a box, violin or beeswarm plot

## Your own files

| File | Needs |
|---|---|
| Samples | First column matches the count column names, plus a text column with 2 to 4 groups |
| Counts | Gene IDs first, then one numeric column per sample |
| DE results | Gene IDs first, plus `log2FoldChange`, `pvalue` and `padj`. `symbol` is optional |

Labels on the differential expression tab say HD, so edit `R/functions.R` for other comparisons.

## Tests

```bash
Rscript tests/testthat.R
```
