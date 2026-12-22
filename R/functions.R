# Data loading and plots, kept free of Shiny so they can be tested on their own.
# Shiny sources everything in R/ automatically.

GROUP_COLORS <- c("#257de0", "#f47230", "#00b894", "#6a4ce2")

read_table <- function(path, row_names = FALSE) {
  # UTF-8-BOM strips the invisible marker Excel puts at the start of a CSV.
  df <- read.csv(path, check.names = FALSE, fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE)
  if (!row_names) return(df)
  if (anyDuplicated(df[[1]])) stop("Gene IDs in the first column must be unique.")
  mat <- as.matrix(df[-1])
  if (!is.numeric(mat)) stop("Every column after the first must be numeric.")
  rownames(mat) <- df[[1]]
  mat
}

require_columns <- function(df, cols, what) {
  missing <- setdiff(cols, names(df))
  if (length(missing)) stop(what, " is missing column(s): ", toString(missing))
  df
}

# Put metadata in the same order as the count columns, matching on sample name.
align_samples <- function(metadata, counts) {
  idx <- match(colnames(counts), metadata[[1]])
  if (anyNA(idx)) {
    stop("No metadata for sample(s): ", toString(head(colnames(counts)[is.na(idx)], 5)))
  }
  metadata[idx, , drop = FALSE]
}

summarize_columns <- function(df) {
  describe <- function(x) {
    if (is.numeric(x)) return(sprintf("%.2f (SD %.2f)", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE)))
    u <- unique(x)
    if (length(u) > 6) sprintf("%d distinct values", length(u)) else toString(u)
  }
  data.frame(
    Column = names(df),
    Type = vapply(df, function(x) class(x)[1], ""),
    Summary = vapply(df, describe, ""),
    Missing = vapply(df, function(x) sum(is.na(x)), 0L),
    row.names = NULL
  )
}

gene_stats <- function(counts) {
  data.frame(
    gene = rownames(counts),
    median = apply(counts, 1, median),
    variance = apply(counts, 1, var),
    nonzero = rowMeans(counts > 0) * 100
  )
}

# variance_pct: keep genes at or above this variance percentile.
# nonzero_pct: keep genes detected in at least this percentage of samples.
passes_filter <- function(stats, variance_pct, nonzero_pct) {
  stats$variance >= quantile(stats$variance, variance_pct / 100) & stats$nonzero >= nonzero_pct
}

run_pca <- function(counts) {
  x <- t(log2(counts + 1))
  x <- x[, apply(x, 2, var) > 0, drop = FALSE]
  fit <- prcomp(x, center = TRUE, scale. = FALSE)
  list(scores = fit$x, explained = fit$sdev^2 / sum(fit$sdev^2))
}

app_theme <- function() {
  theme_minimal(base_size = 15) +
    theme(panel.grid.minor = element_blank(), legend.position = "top", legend.justification = "left")
}

plot_distribution <- function(metadata, variable, group) {
  ggplot(metadata, aes(.data[[variable]], fill = .data[[group]])) +
    geom_histogram(bins = 20, color = "white", position = "stack") +
    scale_fill_manual(values = GROUP_COLORS) +
    labs(x = variable, y = "Samples", fill = NULL) +
    app_theme()
}

plot_diagnostic <- function(stats, keep, y, y_label, log_y = FALSE) {
  stats$status <- ifelse(keep, "Kept", "Filtered out")
  p <- ggplot(stats[order(keep), ], aes(median + 1, if (log_y) .data[[y]] + 1 else .data[[y]], color = status)) +
    geom_point(size = 0.8, alpha = 0.5) +
    scale_x_log10() +
    scale_color_manual(values = c("Kept" = "#257de0", "Filtered out" = "#c4c4c4")) +
    labs(x = "Median count + 1", y = y_label, color = NULL) +
    app_theme()
  if (log_y) p + scale_y_log10() else p
}

plot_heatmap <- function(counts, group, n_genes = 50) {
  x <- log2(counts + 1)
  v <- apply(x, 1, var)
  x <- x[head(order(-v), n_genes), , drop = FALSE]
  z <- t(scale(t(x)))
  z <- pmax(pmin(z, 2.5), -2.5)
  groups <- factor(group)
  colors <- setNames(GROUP_COLORS[seq_along(levels(groups))], levels(groups))
  heatmap(z, scale = "none", col = hcl.colors(101, "Blue-Red 3"), zlim = c(-2.5, 2.5),
          ColSideColors = colors[as.character(groups)], margins = c(6, 9))
  legend("topright", legend = names(colors), fill = colors, border = NA, bty = "n", cex = 0.9)
}

plot_pca <- function(pca, metadata, x, y, group) {
  df <- data.frame(x = pca$scores[, x], y = pca$scores[, y], group = metadata[[group]])
  axis <- function(i) sprintf("PC%d (%.1f%% of variance)", i, pca$explained[i] * 100)
  ggplot(df, aes(x, y, color = group)) +
    geom_point(size = 3, alpha = 0.85) +
    scale_color_manual(values = GROUP_COLORS) +
    labs(x = axis(x), y = axis(y), color = NULL) +
    app_theme()
}

de_status <- function(de, alpha, min_lfc) {
  sig <- !is.na(de$padj) & de$padj < alpha & abs(de$log2FoldChange) >= min_lfc
  factor(ifelse(!sig, "Not significant", ifelse(de$log2FoldChange > 0, "Higher in HD", "Lower in HD")),
         levels = c("Higher in HD", "Lower in HD", "Not significant"))
}

plot_volcano <- function(de, alpha, min_lfc, n_labels = 10) {
  de$status <- de_status(de, alpha, min_lfc)
  de <- de[!is.na(de$padj), ]
  de$y <- -log10(pmax(de$padj, 1e-300))
  top <- head(de[de$status != "Not significant", ][order(de$padj[de$status != "Not significant"]), ], n_labels)
  ggplot(de[order(de$status, decreasing = TRUE), ], aes(log2FoldChange, y, color = status)) +
    geom_point(size = 1.1, alpha = 0.6) +
    geom_text(data = top, aes(label = symbol), color = "black", size = 4, vjust = -0.8,
              check_overlap = TRUE, show.legend = FALSE) +
    scale_color_manual(values = c("Higher in HD" = "#dc3c3d", "Lower in HD" = "#257de0",
                                  "Not significant" = "#c4c4c4"), drop = FALSE) +
    labs(x = "log2 fold change (HD vs control)", y = "-log10 adjusted p", color = NULL) +
    app_theme()
}

plot_histogram <- function(de, column) {
  ggplot(de[!is.na(de[[column]]), ], aes(.data[[column]])) +
    geom_histogram(bins = 50, fill = "#257de0", color = "white") +
    labs(x = column, y = "Genes") +
    app_theme()
}

plot_gene <- function(counts, metadata, gene, group, type, label = gene) {
  df <- data.frame(count = counts[gene, ], group = metadata[[group]])
  numeric_group <- is.numeric(df$group)
  p <- ggplot(df, aes(group, count + 1)) +
    scale_y_log10() +
    labs(title = label, x = group, y = "Normalized count + 1 (log scale)") +
    app_theme() + theme(legend.position = "none")
  if (numeric_group) return(p + geom_point(size = 2.5, color = "#257de0", alpha = 0.8))
  p <- p + aes(fill = group, color = group) + scale_fill_manual(values = GROUP_COLORS) +
    scale_color_manual(values = GROUP_COLORS)
  switch(type,
    "Boxplot" = p + geom_boxplot(alpha = 0.3, outlier.shape = NA) + geom_jitter(width = 0.12, size = 2, alpha = 0.7),
    "Violin" = p + geom_violin(alpha = 0.3) + geom_jitter(width = 0.08, size = 2, alpha = 0.7),
    "Beeswarm" = p + ggbeeswarm::geom_beeswarm(size = 2.5, alpha = 0.8, cex = 2),
    stop("unknown plot type: ", type)
  )
}
