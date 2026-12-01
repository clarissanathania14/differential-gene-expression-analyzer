# ============================================================
# DIFFERENTIAL GENE EXPRESSION ANALYZER
# Final Shiny application | Bulk RNA-seq | DESeq2 | v3
# Fixed: outputs now wait for completed analysis before rendering.
# Note: Run the analysis button after uploading/selecting samples.
# ============================================================

# Install once, if needed:
# install.packages(c("shiny", "bslib", "ggplot2", "DT", "pheatmap"))
# if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
# BiocManager::install("DESeq2")

library(shiny)
library(bslib)
library(ggplot2)
library(DT)
library(DESeq2)
library(pheatmap)

options(shiny.maxRequestSize = 150 * 1024^2)

# GSE231397: treatment assignments from the NCBI GEO sample list.
geo_groups <- c(
  GSM7270183 = "Vehicle",       GSM7270185 = "Fulvestrant",
  GSM7270186 = "E2",            GSM7270187 = "Fulvestrant_E2",
  GSM7270188 = "Vehicle",       GSM7270189 = "Fulvestrant",
  GSM7270190 = "E2",            GSM7270192 = "Fulvestrant_E2",
  GSM7270193 = "Vehicle",       GSM7270194 = "Fulvestrant",
  GSM7270195 = "E2",            GSM7270196 = "Fulvestrant_E2"
)

# ------------------------------------------------------------
# 1. INPUT FUNCTIONS
# ------------------------------------------------------------

read_uploaded <- function(upload) {
  nm <- tolower(upload$name)
  con <- if (grepl("\\.gz$", nm)) {
    gzfile(upload$datapath, open = "rt")
  } else {
    file(upload$datapath, open = "rt")
  }
  on.exit(close(con))

  if (grepl("\\.csv(\\.gz)?$", nm)) {
    read.csv(con, check.names = FALSE, stringsAsFactors = FALSE)
  } else {
    read.delim(con, check.names = FALSE, stringsAsFactors = FALSE)
  }
}

make_demo <- function() {
  set.seed(231397)
  groups <- rep(c("Vehicle", "E2", "Fulvestrant", "Fulvestrant_E2"), each = 3)
  base <- rgamma(500, shape = 3, scale = 45)
  mat <- sapply(groups, function(g) {
    mu <- base
    if (g == "E2") mu[1:65] <- mu[1:65] * 4
    if (g == "Fulvestrant") mu[66:130] <- mu[66:130] * 0.25
    rnbinom(length(mu), mu = mu, size = 15)
  })
  rownames(mat) <- paste0("SIM_GENE_", seq_len(nrow(mat)))
  colnames(mat) <- paste0("demo_", seq_len(ncol(mat)))
  list(
    counts = mat,
    metadata = data.frame(sample_id = colnames(mat), condition = groups),
    demo = TRUE
  )
}

load_counts <- function(count_upload, metadata_upload = NULL) {
  tbl <- read_uploaded(count_upload)
  if (ncol(tbl) < 3) stop("File needs gene IDs and at least two sample columns.")

  if (is.null(metadata_upload)) {
    sample_ids <- intersect(colnames(tbl), names(geo_groups))
    if (length(sample_ids) < 2) {
      stop("GEO sample IDs not recognized. Upload a sample metadata file.")
    }
    meta <- data.frame(
      sample_id = sample_ids,
      condition = unname(geo_groups[sample_ids])
    )
  } else {
    meta <- read_uploaded(metadata_upload)
    if (!all(c("sample_id", "condition") %in% names(meta))) {
      stop("Metadata must include sample_id and condition columns.")
    }
    meta <- meta[, c("sample_id", "condition"), drop = FALSE]
    meta$sample_id <- trimws(as.character(meta$sample_id))
    meta$condition <- trimws(as.character(meta$condition))
  }

  if (anyNA(meta) || anyDuplicated(meta$sample_id) ||
      any(meta$sample_id == "") || any(meta$condition == "")) {
    stop("Metadata has missing, empty, or duplicated sample information.")
  }
  if (!all(meta$sample_id %in% colnames(tbl))) {
    stop("Sample IDs in metadata do not match the count matrix.")
  }

  gene_col <- if ("gene_id" %in% colnames(tbl)) {
    "gene_id"
  } else if ("GeneID" %in% colnames(tbl)) {
    "GeneID"
  } else {
    colnames(tbl)[1]
  }
  ids <- as.character(tbl[[gene_col]])
  if (anyNA(ids) || any(ids == "") || anyDuplicated(ids)) {
    stop("Gene IDs must be unique and non-empty.")
  }

  data_cols <- tbl[, meta$sample_id, drop = FALSE]
  if (!all(vapply(data_cols, is.numeric, logical(1)))) {
    stop("Sample columns must contain numeric raw counts.")
  }
  mat <- as.matrix(data_cols)
  rownames(mat) <- ids
  if (anyNA(mat) || any(!is.finite(mat)) || any(mat < 0) ||
      any(mat != round(mat)) || any(mat > .Machine$integer.max)) {
    stop("DESeq2 needs nonnegative integer raw counts (not FPKM/TPM).")
  }
  storage.mode(mat) <- "integer"
  list(counts = mat, metadata = meta, demo = FALSE)
}

# ------------------------------------------------------------
# 2. PLOTTING HELPERS
# ------------------------------------------------------------

sig_colors <- c(
  "Upregulated" = "#B05A51",
  "Downregulated" = "#3E7892",
  "Not significant" = "#BAC1C7"
)

condition_colors <- function(x) {
  values <- sort(unique(as.character(x)))
  setNames(grDevices::hcl.colors(length(values), "Dark 3"), values)
}

classify_genes <- function(x, fdr, lfc) {
  up <- !is.na(x$padj) & !is.na(x$log2FoldChange) &
    x$padj < fdr & x$log2FoldChange >= lfc
  down <- !is.na(x$padj) & !is.na(x$log2FoldChange) &
    x$padj < fdr & x$log2FoldChange <= -lfc
  factor(ifelse(up, "Upregulated", ifelse(down, "Downregulated", "Not significant")),
         levels = names(sig_colors))
}

chart_theme <- function() {
  theme_minimal(base_size = 13, base_family = "serif") +
    theme(
      plot.title = element_text(face = "bold", color = "#243B50"),
      panel.grid.minor = element_blank(),
      legend.position = "bottom"
    )
}

make_volcano <- function(a, x, fdr, lfc) {
  x$height <- -log10(pmax(x$padj, .Machine$double.xmin))
  x <- x[is.finite(x$height) & is.finite(x$log2FoldChange), , drop = FALSE]
  ggplot(x, aes(log2FoldChange, height, color = status)) +
    geom_point(size = 1.5, alpha = 0.7) +
    geom_hline(yintercept = -log10(fdr), linetype = "dashed", color = "#7D8993") +
    geom_vline(xintercept = c(-lfc, lfc), linetype = "dashed", color = "#7D8993") +
    scale_color_manual(values = sig_colors, drop = FALSE) +
    labs(title = "Volcano plot", subtitle = paste(a$test, "vs", a$control),
         x = "Log2 fold change", y = "-Log10 adjusted p-value", color = NULL) +
    chart_theme()
}

pca_data <- function(a) {
  if (is.null(a$vsd) || !methods::is(a$vsd, "DESeqTransform")) {
    stop("PCA requires completed variance-stabilized expression data.")
  }
  DESeq2::plotPCA(
    a$vsd, intgroup = "condition", returnData = TRUE,
    ntop = min(500, nrow(a$vsd))
  )
}

make_pca <- function(a) {
  pc <- pca_data(a)
  v <- round(100 * attr(pc, "percentVar"), 1)
  ggplot(pc, aes(PC1, PC2, color = condition)) +
    geom_point(size = 3.7) +
    geom_text(aes(label = name), vjust = -0.8, size = 3,
              check_overlap = TRUE, show.legend = FALSE) +
    scale_color_manual(values = condition_colors(pc$condition)) +
    labs(title = "Principal component analysis", subtitle = "One point per sample",
         x = paste0("PC1 (", v[1], "% variance)"),
         y = paste0("PC2 (", v[2], "% variance)"), color = "Condition") +
    chart_theme()
}

heatmap_ids <- function(a, x, n = 25) {
  sig <- x[x$status != "Not significant" & !is.na(x$padj), , drop = FALSE]
  ranked <- if (nrow(sig) >= 2) sig else x[!is.na(x$padj), , drop = FALSE]
  head(intersect(ranked$gene_id, rownames(a$vsd)), n)
}

make_heatmap <- function(a, x, n = 25) {
  if (is.null(a$vsd) || !methods::is(a$vsd, "DESeqTransform")) {
    stop("Heatmap requires completed variance-stabilized expression data.")
  }
  ids <- heatmap_ids(a, x, n)
  if (length(ids) < 2) stop("Not enough valid genes for a heatmap.")
  mat <- SummarizedExperiment::assay(a$vsd)[ids, , drop = FALSE]
  mat <- mat[apply(mat, 1, sd) > 0, , drop = FALSE]
  if (nrow(mat) < 2) stop("Not enough variable genes for a heatmap.")
  ann <- data.frame(Condition = as.character(a$metadata$condition),
                    row.names = a$metadata$sample_id)
  pheatmap::pheatmap(
    mat, scale = "row", cluster_rows = TRUE, cluster_cols = TRUE,
    annotation_col = ann,
    annotation_colors = list(Condition = condition_colors(ann$Condition)),
    color = grDevices::colorRampPalette(c("#3E7892", "white", "#B05A51"))(80),
    fontsize_row = 9, fontsize_col = 9,
    main = "Expression heatmap (row Z-scores)", silent = TRUE
  )
}

make_boxplot <- function(a) {
  if (is.null(a$vsd) || !methods::is(a$vsd, "DESeqTransform")) {
    stop("Boxplot requires completed variance-stabilized expression data.")
  }
  mat <- SummarizedExperiment::assay(a$vsd)
  x <- data.frame(
    sample = factor(rep(colnames(mat), each = nrow(mat)), levels = colnames(mat)),
    expression = as.vector(mat),
    condition = rep(as.character(a$metadata$condition), each = nrow(mat))
  )
  ggplot(x, aes(sample, expression, fill = condition)) +
    geom_boxplot(outlier.shape = NA, width = 0.7) +
    scale_fill_manual(values = condition_colors(x$condition)) +
    labs(title = "Sample expression distributions",
         subtitle = "Variance-stabilized values across genes",
         x = "Sample", y = "Variance-stabilized expression", fill = "Condition") +
    chart_theme() + theme(axis.text.x = element_text(angle = 50, hjust = 1))
}

make_ma <- function(a, x, lfc) {
  x <- x[is.finite(x$baseMean) & is.finite(x$log2FoldChange), , drop = FALSE]
  ggplot(x, aes(log10(baseMean + 1), log2FoldChange, color = status)) +
    geom_point(size = 1.5, alpha = 0.65) +
    geom_hline(yintercept = 0, color = "#52616D") +
    geom_hline(yintercept = c(-lfc, lfc), linetype = "dashed", color = "#7D8993") +
    scale_color_manual(values = sig_colors, drop = FALSE) +
    labs(title = "MA plot", subtitle = paste(a$test, "vs", a$control),
         x = "Log10(mean normalized counts + 1)", y = "Log2 fold change", color = NULL) +
    chart_theme()
}

# ------------------------------------------------------------
# 3. USER INTERFACE
# ------------------------------------------------------------

help_box <- function(id) {
  div(class = "interpretation",
      div(class = "interpretation-title", "HOW TO READ THIS"),
      textOutput(id))
}

plot_panel <- function(plot_id, help_id, height = "510px") {
  tagList(
    help_box(help_id),
    div(class = "plot-shell", plotOutput(plot_id, height = height))
  )
}

ui <- bslib::page_sidebar(
  theme = bslib::bs_theme(
    version = 5, bg = "#E3E3E3", fg = "#293D4B", primary = "#30495D"
  ),
  fillable = FALSE,
  window_title = "Differential Gene Expression Analyzer",
  title = div(class = "app-header",
    div(class = "eyebrow", "BULK RNA-SEQ  /  BIOINFORMATICS DASHBOARD"),
    h1("Differential Gene Expression Analyzer"),
    p("Upload raw RNA-seq counts, compare biological conditions with DESeq2, and explore the results with accessible scientific visualizations.")
  ),
  sidebar = bslib::sidebar(
    title = "Analysis controls", id = "input_sidebar", open = "open", width = 330,
    bslib::accordion(
      id = "control_sections", multiple = TRUE,
      open = c("data", "comparison", "thresholds"),
      bslib::accordion_panel("01  Dataset", value = "data",
        radioButtons("source", "Source", selected = "demo",
          choices = c("Simulated example" = "demo", "Upload RNA-seq data" = "upload")),
        conditionalPanel("input.source == 'upload'",
          fileInput("counts_file", "Raw count matrix", accept = c(".csv", ".txt", ".tsv", ".gz")),
          fileInput("metadata_file", "Sample metadata (optional for GSE231397)",
                    accept = c(".csv", ".txt", ".tsv")),
          p(class = "hint", "For other datasets, metadata needs sample_id and condition columns.")
        )
      ),
      bslib::accordion_panel("02  Compare groups", value = "comparison",
        selectInput("test", "Test condition", choices = NULL),
        selectInput("control", "Reference condition", choices = NULL),
        p(class = "hint", "Positive log2 fold change means higher in the test group.")
      ),
      bslib::accordion_panel("03  Gene thresholds", value = "thresholds",
        numericInput("fdr", "Adjusted p-value below", value = 0.05,
                     min = 0.001, max = 0.2, step = 0.01),
        numericInput("lfc", "Absolute log2 fold change at least", value = 1,
                     min = 0, max = 10, step = 0.5),
        sliderInput("heat_n", "Genes in heatmap", min = 10, max = 50,
                    value = 25, step = 5),
        p(class = "hint", "Thresholds change classifications and plots without refitting the model.")
      )
    ),
    div(class = "sidebar-action",
      actionButton("run", "Run DESeq2 analysis", class = "btn-primary run-btn", width = "100%")
    ),
    bslib::accordion(
      id = "export_accordion", open = FALSE,
      bslib::accordion_panel("04  Download results", value = "exports",
        downloadButton("download_deg", "Differential expression CSV", class = "export-btn"),
        downloadButton("download_norm", "Normalized counts CSV", class = "export-btn"),
        selectInput("plot_choice", "Plot to download",
          choices = c("Volcano" = "volcano", "PCA" = "pca",
                      "Heatmap" = "heatmap", "Boxplot" = "boxplot", "MA plot" = "ma")),
        downloadButton("download_plot", "Download plot PNG", class = "export-btn")
      )
    ),
    p(class = "hint", "Collapse this sidebar to give more room to the results.")
  ),
  tags$head(tags$style(HTML("
    body, .bslib-page-sidebar, .sidebar, .card, .form-control, .btn,
    .nav-link, .dataTables_wrapper {
      font-family: 'Adobe Caslon Pro', 'Adobe Caslon', Georgia, serif;
    }
    body, .bslib-page-sidebar { background: #E3E3E3 !important; }
    .app-header { padding: 12px 4px 9px; }
    .app-header h1 { color: #243B50; font-size: 2.05rem; margin: 5px 0; }
    .app-header p { color: #566B7C; font-size: 1rem; max-width: 980px; margin: 0; }
    .eyebrow { color: #557287; letter-spacing: 1.5px; font-size: .75rem; font-weight: bold; }
    .sidebar { background: #F8F9FA !important; }
    .sidebar .accordion-button { font-weight: bold; color: #30495D; }
    .sidebar-action { margin: 16px 0; }
    .run-btn { border-radius: 8px; padding: 11px; font-weight: bold; }
    .export-btn { width: 100%; margin: 4px 0 9px; text-align: left;
                  background: white; border: 1px solid #CDD6DD; border-radius: 8px; }
    .hint { color: #687B89; font-size: .84rem; line-height: 1.4; }
    .card { border: 1px solid #D3DCE1; border-radius: 14px; background: white;
            box-shadow: 0 3px 10px rgba(30,50,65,.05); max-width: 100%; }
    .nav-link { font-size: .99rem; font-weight: 600; }
    .nav-tabs .nav-link.active { color: #30495D; }
    .tab-pane, .tab-content { min-width: 0; max-width: 100%; }
    .tab-pane { padding: 15px 4px; }
    .interpretation { padding: 17px 20px; background: #F1F4F5;
      border-left: 4px solid #698B9B; border-radius: 9px; color: #354A5B;
      line-height: 1.52; margin: 0 0 18px; max-width: 100%; box-sizing: border-box;
      position: relative; z-index: 1; overflow-wrap: anywhere; }
    .interpretation-title { color: #30495D; font-size: .8rem;
      font-weight: bold; letter-spacing: 1.3px; margin-bottom: 7px; }
    .table-shell { width: 100%; max-width: 100%; overflow-x: auto;
                   box-sizing: border-box; padding: 10px 2px; }
    .table-shell .dataTables_wrapper { width: 100%; max-width: 100%; }
    .table-shell .dataTables_scroll { width: 100%; max-width: 100%; }
    .table-shell .dataTables_scrollBody { overflow-x: auto !important; }
    .table-shell .dataTable { font-size: .92rem; }
    .table-shell .dataTables_filter, .table-shell .dataTables_length {
      margin: 5px 0 12px; }
    .plot-shell { max-width: 100%; overflow-x: auto; }
    .metric-row { display: flex; flex-wrap: wrap; gap: 12px; margin: 12px 0 22px; }
    .metric { flex: 1 1 155px; border: 1px solid #E0E7EB;
      background: #F5F7F8; border-radius: 10px; padding: 15px; }
    .metric-label { color: #617583; font-size: .84rem; }
    .metric-value { color: #263D50; font-size: 1.7rem; font-weight: bold; }
    .section-heading { color: #30495D; margin: 16px 0 13px; }
  "))),
  bslib::navset_card_tab(
    id = "output_tab", selected = "Overview", full_screen = TRUE,
    bslib::nav_panel("Overview",
      uiOutput("analysis_banner"),
      div(class = "metric-row",
        div(class = "metric", div(class = "metric-label", "Samples"),
            div(class = "metric-value", textOutput("metric_samples"))),
        div(class = "metric", div(class = "metric-label", "Genes analyzed"),
            div(class = "metric-value", textOutput("metric_genes"))),
        div(class = "metric", div(class = "metric-label", "Upregulated"),
            div(class = "metric-value", textOutput("metric_up"))),
        div(class = "metric", div(class = "metric-label", "Downregulated"),
            div(class = "metric-value", textOutput("metric_down")))
      ),
      help_box("overview_help"),
      h4(class = "section-heading", "Sample distribution by condition"),
      plotOutput("group_plot", height = "290px"),
      tableOutput("group_table")
    ),
    bslib::nav_panel("DEG Table",
      h4(class = "section-heading", "Differential expression results"),
      help_box("deg_help"),
      bslib::accordion(id = "deg_accordion", open = "table",
        bslib::accordion_panel("Show / hide the full DEG table", value = "table",
          div(class = "table-shell", DTOutput("deg_table"))
        )
      )
    ),
    bslib::nav_panel("Volcano", plot_panel("volcano", "volcano_help")),
    bslib::nav_panel("PCA", plot_panel("pca", "pca_help")),
    bslib::nav_panel("Heatmap", plot_panel("heatmap", "heatmap_help", "680px")),
    bslib::nav_panel("Boxplot", plot_panel("boxplot", "boxplot_help")),
    bslib::nav_panel("MA Plot", plot_panel("ma", "ma_help"))
  )
)

# ------------------------------------------------------------
# 4. SERVER
# ------------------------------------------------------------

server <- function(input, output, session) {
  analysis <- reactiveVal(NULL)

  dataset <- reactive({
    if (identical(input$source, "demo")) return(make_demo())
    req(input$counts_file)
    load_counts(input$counts_file, input$metadata_file)
  })

  observeEvent(dataset(), {
    groups <- unique(dataset()$metadata$condition)
    updateSelectInput(session, "test", choices = groups,
                      selected = if (length(groups) >= 2) groups[2] else groups[1])
    updateSelectInput(session, "control", choices = groups, selected = groups[1])
  })

  # Prevent old results from being shown after changing data or groups.
  observeEvent(list(input$source, input$counts_file, input$metadata_file,
                    input$test, input$control), {
    analysis(NULL)
  }, ignoreInit = TRUE)

  observeEvent(input$run, {
    analysis(NULL)
    if (is.null(input$test) || is.null(input$control) ||
        identical(input$test, input$control)) {
      showNotification("Choose two different conditions.", type = "error")
      return()
    }

    withProgress(message = "Analyzing RNA-seq counts...", value = 0, {
      ans <- tryCatch({
        d <- dataset()
        meta <- d$metadata
        rownames(meta) <- meta$sample_id
        meta <- meta[colnames(d$counts), , drop = FALSE]
        meta$condition <- factor(meta$condition)
        if (nlevels(meta$condition) < 2 || any(table(meta$condition) < 2)) {
          stop("Each condition must have at least two biological replicates.")
        }

        incProgress(0.2, detail = "Filtering low-count genes")
        dds <- DESeq2::DESeqDataSetFromMatrix(
          countData = d$counts, colData = meta, design = ~ condition
        )
        dds <- dds[rowSums(DESeq2::counts(dds) >= 10) >= 2, ]
        if (nrow(dds) < 2) stop("Too few genes remain after filtering.")

        incProgress(0.35, detail = "Fitting the DESeq2 model")
        dds <- DESeq2::DESeq(dds, quiet = TRUE)
        res <- DESeq2::results(
          dds, contrast = c("condition", input$test, input$control)
        )
        deg <- data.frame(gene_id = rownames(res), as.data.frame(res),
                          row.names = NULL, check.names = FALSE)
        deg <- deg[order(deg$padj, na.last = TRUE), , drop = FALSE]

        incProgress(0.3, detail = "Preparing PCA, heatmap, and boxplot data")
        vsd <- DESeq2::varianceStabilizingTransformation(dds, blind = FALSE)
        norm <- data.frame(
          gene_id = rownames(dds), DESeq2::counts(dds, normalized = TRUE),
          row.names = NULL, check.names = FALSE
        )

        incProgress(0.15, detail = "Finished")
        list(
          deg = deg, norm = norm, vsd = vsd, metadata = meta,
          demo = d$demo, test = input$test, control = input$control,
          samples = ncol(dds), genes = nrow(dds)
        )
      }, error = function(e) {
        showNotification(paste("Analysis failed:", conditionMessage(e)),
                         type = "error", duration = 15)
        NULL
      })
      analysis(ans)
    })
  })

  annotated <- reactive({
    a <- req(analysis())
    req(input$fdr, input$lfc)
    validate(need(input$fdr > 0 && input$fdr < 1 && input$lfc >= 0,
                  "Choose valid significance thresholds."))
    x <- a$deg
    x$status <- classify_genes(x, input$fdr, input$lfc)
    x
  })

  # ---- Overview ----
  output$analysis_banner <- renderUI({
    a <- analysis()
    if (is.null(a)) {
      div(class = "interpretation", "No analysis has been run yet. Choose a dataset and comparison in the sidebar, then click Run DESeq2 analysis. The tabs will display plots once processing finishes.")
    } else {
      div(class = "interpretation",
        strong(if (a$demo) "SIMULATED EXAMPLE — NOT BIOLOGICAL DATA" else "REAL RNA-SEQ DATA"),
        div(paste("Completed:", a$test, "vs", a$control,
                  "|", a$samples, "samples included in the model."))
      )
    }
  })
  # Show a neutral placeholder until the first successful analysis.
  # Read the reactive result before accessing its fields to avoid
  # errors while the Overview tab is waiting for data.
  output$metric_samples <- renderText({
    a <- analysis()
    if (is.null(a)) return("--")
    as.character(a$samples)
  })

  output$metric_genes <- renderText({
    a <- analysis()
    if (is.null(a)) return("--")
    base::formatC(as.integer(a$genes), format = "d", big.mark = ",")
  })

  output$metric_up <- renderText({
    a <- analysis()
    if (is.null(a)) return("--")
    sum(annotated()$status == "Upregulated")
  })

  output$metric_down <- renderText({
    a <- analysis()
    if (is.null(a)) return("--")
    sum(annotated()$status == "Downregulated")
  })

  output$group_plot <- renderPlot({
    a <- analysis()
    validate(need(!is.null(a), "Run DESeq2 analysis to see sample distribution."))
    x <- as.data.frame(table(a$metadata$condition))
    names(x) <- c("condition", "samples")
    ggplot(x, aes(condition, samples, fill = condition)) +
      geom_col(width = 0.65, show.legend = FALSE) +
      geom_text(aes(label = samples), vjust = -0.5, size = 5) +
      scale_fill_manual(values = condition_colors(x$condition)) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.2))) +
      labs(x = "Experimental condition", y = "Samples") + chart_theme()
  })
  output$group_table <- renderTable({
    a <- analysis()
    validate(need(!is.null(a), "Run DESeq2 analysis to see sample groups."))
    x <- as.data.frame(table(a$metadata$condition))
    names(x) <- c("Condition", "Biological replicates")
    x
  }, striped = TRUE)
  output$overview_help <- renderText({
    a <- analysis()
    if (is.null(a)) return("After you run the analysis, this panel will explain the sample groups and the comparison you selected.")
    paste0("The analysis contains ", a$samples, " samples in ",
           length(unique(a$metadata$condition)), " groups. The selected comparison is ",
           a$test, " (", sum(a$metadata$condition == a$test), " samples) versus ",
           a$control, " (", sum(a$metadata$condition == a$control), " samples). ",
           "The bar chart below shows how samples are distributed. ",
           "DESeq2 uses all included groups to estimate variation and reports the selected comparison.")
  })

  # ---- Table: explanation is ABOVE the collapsible, scrollable table ----
  output$deg_table <- DT::renderDT({
    a <- analysis()
    validate(need(!is.null(a), "Run DESeq2 analysis to display the differential expression table."))
    x <- annotated()
    tab <- x[, c("gene_id", "baseMean", "log2FoldChange", "pvalue", "padj", "status")]
    tab$baseMean <- round(tab$baseMean, 2)
    tab$log2FoldChange <- round(tab$log2FoldChange, 3)
    tab$pvalue <- formatC(tab$pvalue, format = "e", digits = 2)
    tab$padj <- formatC(tab$padj, format = "e", digits = 2)
    DT::datatable(
      tab, rownames = FALSE, filter = "top", width = "100%",
      options = list(
        pageLength = 10, lengthMenu = c(10, 25, 50),
        scrollX = TRUE, autoWidth = FALSE, dom = "lftip"
      )
    )
  }, server = TRUE)
  output$deg_help <- renderText({
    a <- analysis()
    if (is.null(a)) return("The table will list each gene, its fold change, its p-value, and its adjusted p-value after the analysis runs. Use the filters to search the results.")
    paste0("Each row is a gene. baseMean is its average normalized count. ",
           "A positive log2 fold change means higher expression in ", a$test,
           "; negative means higher in ", a$control,
           ". +1 is roughly double, and -1 is roughly half. ",
           "The adjusted p-value (padj) accounts for testing many genes. ",
           "Small values appear in scientific notation (e.g., 2.4e-08). ",
           "Use the table filters to find genes, and click the heading below to collapse the table.")
  })

  # ---- Volcano ----
  output$volcano <- renderPlot({
    a <- analysis()
    validate(need(!is.null(a), "Run DESeq2 analysis to see the volcano plot."))
    make_volcano(a, annotated(), input$fdr, input$lfc)
  })
  output$volcano_help <- renderText({
    a <- analysis()
    if (is.null(a)) return("A volcano plot shows both the size of a gene-expression change and how statistically convincing it is. Run an analysis to see specific counts.")
    x <- annotated()
    paste0("Each dot represents a gene. Right-hand dots are higher in ", a$test,
           "; left-hand dots are higher in ", a$control,
           ". Dots higher up have smaller adjusted p-values. At your current cutoffs, ",
           sum(x$status == "Upregulated"), " genes are upregulated and ",
           sum(x$status == "Downregulated"), " are downregulated. ",
           "Grey dots do not meet both thresholds.")
  })

  # ---- PCA ----
  output$pca <- renderPlot({
    # Evaluate readiness *before* calling plotPCA's S4 method.
    # This prevents a wrapped Shiny silent exception from becoming a red error.
    a <- analysis()
    validate(need(!is.null(a), "Run DESeq2 analysis to see the PCA plot."))
    validate(need(!is.null(a$vsd), "Variance-stabilized data are unavailable. Rerun the analysis."))
    make_pca(a)
  })
  output$pca_help <- renderText({
    a <- analysis()
    if (is.null(a)) return("PCA will place each sample as a dot. Samples close together have more similar overall gene-expression profiles. Run the analysis to view sample clustering.")
    pc <- pca_data(a)
    v <- round(100 * attr(pc, "percentVar"), 1)
    d <- as.matrix(dist(pc[, c("PC1", "PC2")]))
    same <- outer(as.character(pc$condition), as.character(pc$condition), "==")
    inside <- d[upper.tri(d) & same]
    across <- d[upper.tri(d) & !same]
    comment <- if (length(inside) && length(across) && median(inside) < median(across)) {
      "On these two axes, samples in the same condition are generally closer together than samples from different conditions."
    } else {
      "On these two axes, some conditions may overlap or replicates may be spread apart. Check the sample labels."
    }
    paste0("Each point is one sample; closer points have more similar expression patterns ",
           "among the 500 most variable genes. PC1 and PC2 explain ", v[1], "% and ",
           v[2], "% of variation. ", comment,
           " PCA is exploratory and does not by itself establish significance.")
  })

  # ---- Heatmap ----
  output$heatmap <- renderPlot({
    a <- analysis()
    validate(need(!is.null(a), "Run DESeq2 analysis to see the expression heatmap."))
    validate(need(!is.null(a$vsd), "Variance-stabilized data are unavailable. Rerun the analysis."))
    hm <- make_heatmap(a, annotated(), input$heat_n)
    grid::grid.newpage()
    grid::grid.draw(hm$gtable)
  })
  output$heatmap_help <- renderText({
    a <- analysis()
    if (is.null(a)) return("The heatmap will compare selected genes across samples using relative expression colors. Run the analysis to see patterns and clustering.")
    x <- annotated()
    n <- length(heatmap_ids(a, x, input$heat_n))
    label <- if (sum(x$status != "Not significant") >= 2) {
      "significant genes"
    } else {
      "top-ranked genes (few passed the thresholds)"
    }
    paste0("The heatmap shows up to ", n, " ", label,
           ". Columns are samples and rows are genes. Red indicates a relatively ",
           "high value for that gene across samples; blue indicates relatively low. ",
           "Colors are row Z-scores, not absolute expression. The clustering trees ",
           "show similarities among the selected genes and samples.")
  })

  # ---- Boxplot ----
  output$boxplot <- renderPlot({
    # Explicitly check the result before calling SummarizedExperiment::assay.
    a <- analysis()
    validate(need(!is.null(a), "Run DESeq2 analysis to see expression boxplots."))
    validate(need(!is.null(a$vsd), "Variance-stabilized data are unavailable. Rerun the analysis."))
    make_boxplot(a)
  })
  output$boxplot_help <- renderText({
    a <- analysis()
    if (is.null(a)) return("Each box will summarize expression values across genes for one sample. Compare medians and spreads to identify unusual sample distributions.")
    paste0("Each box summarizes expression values across genes in one sample ",
           "after variance-stabilizing transformation. The horizontal line is the median ",
           "and the box covers the middle 50% of values. Similar distributions suggest ",
           "the samples are broadly comparable, but this alone cannot rule out batch effects.")
  })

  # ---- MA plot ----
  output$ma <- renderPlot({
    a <- analysis()
    validate(need(!is.null(a), "Run DESeq2 analysis to see the MA plot."))
    make_ma(a, annotated(), input$lfc)
  })
  output$ma_help <- renderText({
    a <- analysis()
    if (is.null(a)) return("The MA plot compares each gene's average expression (horizontal) to its log2 fold change (vertical). Run the analysis to view your results.")
    paste0("Each dot is a gene. Left-to-right shows increasing average expression. ",
           "The vertical axis is the log2 fold change for ", a$test, " vs ", a$control,
           ". Dots near zero show little estimated change; higher or lower dots show ",
           "larger changes. Low-count genes often have more spread. Colored dots meet ",
           "the significance and fold-change cutoffs.")
  })

  # ---- Exports: preserve numeric p-values in CSV ----
  result_name <- function(a, ext) {
    paste0("DGE_", gsub("[^A-Za-z0-9_-]", "_", a$test), "_vs_",
           gsub("[^A-Za-z0-9_-]", "_", a$control), ".", ext)
  }
  output$download_deg <- downloadHandler(
    filename = function() result_name(req(analysis()), "csv"),
    content = function(file) write.csv(annotated(), file, row.names = FALSE)
  )
  output$download_norm <- downloadHandler(
    filename = function() "normalized_counts.csv",
    content = function(file) write.csv(req(analysis())$norm, file, row.names = FALSE)
  )
  output$download_plot <- downloadHandler(
    filename = function() paste0(input$plot_choice, "_plot.png"),
    content = function(file) {
      a <- req(analysis()); x <- annotated()
      if (identical(input$plot_choice, "heatmap")) {
        grDevices::png(file, width = 1500, height = 1150, res = 160)
        on.exit(grDevices::dev.off(), add = TRUE)
        hm <- make_heatmap(a, x, input$heat_n)
        grid::grid.newpage()
        grid::grid.draw(hm$gtable)
      } else {
        p <- switch(input$plot_choice,
          volcano = make_volcano(a, x, input$fdr, input$lfc),
          pca = make_pca(a),
          boxplot = make_boxplot(a),
          ma = make_ma(a, x, input$lfc)
        )
        ggplot2::ggsave(file, plot = p, device = "png",
                        width = 9, height = 6, dpi = 160, bg = "white")
      }
    }
  )
}

# ------------------------------------------------------------
# 5. LAUNCH APP
# ------------------------------------------------------------
shiny::shinyApp(ui = ui, server = server)
