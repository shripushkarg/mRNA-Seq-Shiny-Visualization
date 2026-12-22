library(shiny)
library(bslib)
library(DT)
library(ggplot2)

options(shiny.maxRequestSize = 60 * 1024^2)

ui <- page_navbar(
  title = "Huntington's disease RNA-seq",
  theme = bs_theme(version = 5, primary = "#1b4f8f"),
  sidebar = sidebar(
    width = 290,
    p("Post-mortem prefrontal cortex (BA9) from people with Huntington's disease and neurologically normal controls, GSE64810."),
    accordion(
      open = FALSE,
      accordion_panel(
        "Use your own data",
        fileInput("metadata_file", "Samples CSV", accept = ".csv"),
        fileInput("counts_file", "Normalized counts CSV", accept = ".csv"),
        fileInput("de_file", "DESeq2 results CSV", accept = ".csv"),
        helpText("Up to 60 MB each. The first samples column must match the count column names.")
      )
    )
  ),
  nav_panel(
    "Samples",
    navset_card_tab(
      nav_panel("Summary", DTOutput("sample_summary")),
      nav_panel("Table", DTOutput("sample_table")),
      nav_panel("Distributions", selectInput("sample_var", "Variable", NULL), plotOutput("sample_plot"))
    )
  ),
  nav_panel(
    "Counts",
    layout_columns(
      sliderInput("variance_pct", "Drop genes below this variance percentile", 0, 100, 80, post = "%"),
      sliderInput("nonzero_pct", "Require reads in at least this share of samples", 0, 100, 60, post = "%")
    ),
    textOutput("filter_summary"),
    navset_card_tab(
      nav_panel("Diagnostics", plotOutput("diag_variance"), plotOutput("diag_nonzero")),
      nav_panel("Heatmap", sliderInput("heatmap_genes", "Most variable genes to show", 10, 200, 50, step = 10),
                plotOutput("heatmap", height = "700px")),
      nav_panel("PCA", layout_columns(selectInput("pc_x", "X axis", 1:5, 1), selectInput("pc_y", "Y axis", 1:5, 2)),
                plotOutput("pca"))
    )
  ),
  nav_panel(
    "Differential expression",
    layout_columns(
      selectInput("alpha", "Adjusted p below", c(0.05, 0.01, 0.001)),
      sliderInput("min_lfc", "Absolute log2 fold change at least", 0, 4, 1, step = 0.25)
    ),
    textOutput("de_summary"),
    navset_card_tab(
      nav_panel("Volcano", plotOutput("volcano", height = "560px")),
      nav_panel("Table", downloadButton("de_download", "Download these genes"), DTOutput("de_table")),
      nav_panel("Histograms", plotOutput("hist_p"), plotOutput("hist_lfc"))
    )
  ),
  nav_panel(
    "Single gene",
    layout_columns(
      selectizeInput("gene", "Gene", NULL),
      selectInput("gene_group", "Group by", NULL),
      selectInput("gene_plot_type", "Plot", c("Boxplot", "Violin", "Beeswarm"))
    ),
    plotOutput("gene_plot", height = "520px")
  )
)

server <- function(input, output, session) {
  # An uploaded file replaces the bundled one; problems show as a message, not a crash.
  load_file <- function(upload, default, ...) {
    path <- if (is.null(upload)) file.path("data", default) else upload$datapath
    tryCatch(read_table(path, ...), error = function(e) validate(conditionMessage(e)))
  }
  check <- function(expr) tryCatch(expr, error = function(e) validate(conditionMessage(e)))

  counts <- reactive(load_file(input$counts_file, "counts.csv", row_names = TRUE))
  metadata <- reactive({
    raw <- load_file(input$metadata_file, "metadata.csv")
    check(align_samples(raw, counts()))
  })
  de <- reactive({
    df <- load_file(input$de_file, "de.csv")
    df <- check(require_columns(df, c("log2FoldChange", "pvalue", "padj"), "The DE file"))
    if (!"symbol" %in% names(df)) df$symbol <- df[[1]]
    df
  })
  # First text column with a handful of values, e.g. Diagnosis.
  group_var <- reactive({
    ok <- vapply(metadata(), function(x) !is.numeric(x) && length(unique(x)) %in% 2:4, NA)
    validate(need(any(ok), "The samples file needs a text column with 2 to 4 groups."))
    names(metadata())[ok][1]
  })

  observe({
    numeric <- names(metadata())[vapply(metadata(), is.numeric, NA)]
    updateSelectInput(session, "sample_var", choices = numeric)
    groups <- names(metadata())[-1]
    varies <- vapply(metadata()[-1], function(x) length(unique(x)) > 1, NA)
    updateSelectInput(session, "gene_group", choices = groups[varies], selected = group_var())
  })
  symbols <- reactive({
    ids <- rownames(counts())
    s <- de()$symbol[match(ids, de()[[1]])]
    label <- ifelse(is.na(s) | s == "", ids, paste0(s, " (", ids, ")"))
    setNames(ids, label)
  })
  observe({
    first <- head(de()[[1]][de()[[1]] %in% rownames(counts())], 1)
    # server = TRUE keeps 28,000 options out of the page.
    updateSelectizeInput(session, "gene", choices = symbols(), selected = first, server = TRUE)
  })

  table_opts <- list(pageLength = 10, scrollX = TRUE)
  output$sample_summary <- renderDT(summarize_columns(metadata()), rownames = FALSE, options = table_opts)
  output$sample_table <- renderDT(metadata(), rownames = FALSE, options = table_opts)
  output$sample_plot <- renderPlot({
    req(input$sample_var %in% names(metadata()))
    plot_distribution(metadata(), input$sample_var, group_var())
  })

  stats <- reactive(gene_stats(counts()))
  sliders <- debounce(reactive(list(v = input$variance_pct, n = input$nonzero_pct)), 400)
  keep <- reactive(passes_filter(stats(), sliders()$v, sliders()$n))
  filtered <- reactive({
    validate(need(sum(keep()) >= 10, "Fewer than 10 genes pass. Loosen the filters."))
    counts()[keep(), , drop = FALSE]
  })
  output$filter_summary <- renderText(sprintf(
    "%s of %s genes kept (%.1f%%), %d samples",
    format(sum(keep()), big.mark = ","), format(length(keep()), big.mark = ","), mean(keep()) * 100, ncol(counts())
  ))
  output$diag_variance <- renderPlot(plot_diagnostic(stats(), keep(), "variance", "Variance + 1", log_y = TRUE))
  output$diag_nonzero <- renderPlot(plot_diagnostic(stats(), keep(), "nonzero", "Samples with reads (%)"))
  output$heatmap <- renderPlot(plot_heatmap(filtered(), metadata()[[group_var()]], input$heatmap_genes))
  pca <- reactive(run_pca(filtered()))
  output$pca <- renderPlot(plot_pca(pca(), metadata(), as.integer(input$pc_x), as.integer(input$pc_y), group_var()))

  status <- reactive(de_status(de(), as.numeric(input$alpha), input$min_lfc))
  significant <- reactive({
    df <- de()[status() != "Not significant", ]
    df[order(df$padj), ]
  })
  output$de_summary <- renderText(sprintf("%d genes higher in HD, %d lower", sum(status() == "Higher in HD"),
                                          sum(status() == "Lower in HD")))
  output$volcano <- renderPlot(plot_volcano(de(), as.numeric(input$alpha), input$min_lfc))
  output$de_table <- renderDT({
    num <- names(significant())[vapply(significant(), is.numeric, NA)]
    formatSignif(datatable(significant(), rownames = FALSE, options = table_opts), num, 3)
  })
  output$de_download <- downloadHandler("significant_genes.csv", function(f) write.csv(significant(), f, row.names = FALSE))
  output$hist_p <- renderPlot(plot_histogram(de(), "pvalue"))
  output$hist_lfc <- renderPlot(plot_histogram(de(), "log2FoldChange"))

  output$gene_plot <- renderPlot({
    req(input$gene %in% rownames(counts()), input$gene_group %in% names(metadata()))
    label <- names(symbols())[match(input$gene, symbols())]
    plot_gene(counts(), metadata(), input$gene, input$gene_group, input$gene_plot_type, label)
  })
}

shinyApp(ui, server)
