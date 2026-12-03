# ============================================================
# UNIVERSAL RNA-seq METADATA MAKER
# A standalone Shiny app for creating sample metadata from
# an uploaded gene-by-sample raw count matrix.
#
# Run this file in RStudio. It does NOT perform DESeq2 analysis.
# ============================================================

library(shiny)
library(DT)

# Read CSV, TSV/TXT, and gzipped CSV/TSV files.
read_count_file <- function(file) {
  ext_name <- tolower(file$name)

  con <- if (grepl("\\.gz$", ext_name)) {
    gzfile(file$datapath, open = "rt")
  } else {
    file(file$datapath, open = "rt")
  }
  on.exit(close(con))

  if (grepl("\\.csv(\\.gz)?$", ext_name)) {
    read.csv(con, check.names = FALSE, stringsAsFactors = FALSE)
  } else {
    read.delim(con, check.names = FALSE, stringsAsFactors = FALSE)
  }
}

# Identify the gene ID column and return the remaining column names
# as sample names.
detect_samples <- function(file) {
  tbl <- read_count_file(file)

  if (ncol(tbl) < 3) {
    stop("The file must contain one gene ID column and at least two sample columns.")
  }

  gene_col <- if ("gene_id" %in% names(tbl)) {
    "gene_id"
  } else if ("GeneID" %in% names(tbl)) {
    "GeneID"
  } else {
    names(tbl)[1]
  }

  sample_names <- setdiff(names(tbl), gene_col)

  if (length(sample_names) < 2) {
    stop("At least two sample columns are required.")
  }

  if (anyDuplicated(sample_names)) {
    stop("Sample column names must be unique. Please fix duplicate column names in your count file.")
  }

  if (any(trimws(sample_names) == "")) {
    stop("One or more sample columns have an empty name. Please rename them in your count file.")
  }

  sample_names
}

ui <- fluidPage(
  titlePanel("Universal RNA-seq Metadata Maker"),

  sidebarLayout(
    sidebarPanel(
      h4("1. Upload your count matrix"),
      fileInput(
        "count_file",
        "Raw gene count matrix",
        accept = c(".csv", ".txt", ".tsv", ".gz")
      ),
      helpText(
        "Upload a table with genes in rows, samples in columns, ",
        "and a gene ID column. The file is used to detect sample names."
      ),

      hr(),

      h4("2. Define your conditions"),
      textInput(
        "condition_names",
        "Condition names (separate with commas)",
        value = "Control, Treatment",
        placeholder = "Example: Control, Treatment, Drug_A"
      ),
      helpText("Example: Control, Treatment, Drug_A"),

      hr(),

      h4("3. Assign each sample"),
      uiOutput("sample_assignments"),

      hr(),
      downloadButton("download_metadata", "Download metadata CSV")
    ),

    mainPanel(
      h3("Metadata preview"),
      p("Check that every sample is assigned to the correct condition."),
      DTOutput("metadata_table"),
      br(),
      uiOutput("status_message")
    )
  )
)

server <- function(input, output, session) {

  samples <- reactive({
    req(input$count_file)
    detect_samples(input$count_file)
  })

  conditions <- reactive({
    req(input$condition_names)

    x <- trimws(unlist(
      strsplit(input$condition_names, ",", fixed = TRUE)
    ))
    x <- unique(x[x != ""])

    validate(
      need(length(x) >= 2, "Enter at least two condition names, separated by commas.")
    )

    x
  })

  output$sample_assignments <- renderUI({
    req(samples(), conditions())

    sample_names <- samples()
    condition_names <- conditions()

    tagList(
      lapply(seq_along(sample_names), function(i) {
        selectInput(
          inputId = paste0("condition_", i),
          label = sample_names[i],
          choices = c("Choose a condition..." = "", condition_names),
          selected = ""
        )
      })
    )
  })

  metadata <- reactive({
    req(samples(), conditions())

    sample_names <- samples()

    assignments <- vapply(
      seq_along(sample_names),
      function(i) {
        value <- input[[paste0("condition_", i)]]
        if (is.null(value)) "" else value
      },
      character(1)
    )

    data.frame(
      sample_id = sample_names,
      condition = assignments,
      stringsAsFactors = FALSE
    )
  })

  output$metadata_table <- renderDT({
    req(metadata())

    datatable(
      metadata(),
      rownames = FALSE,
      options = list(
        pageLength = 10,
        searching = FALSE,
        lengthChange = FALSE
      )
    )
  })

  output$status_message <- renderUI({
    req(metadata())

    meta <- metadata()
    missing_assignments <- sum(meta$condition == "")

    if (missing_assignments > 0) {
      return(
        tags$p(
          style = "color: #b45309; font-weight: bold;",
          paste(
            missing_assignments,
            "sample(s) still need a condition assignment."
          )
        )
      )
    }

    if (length(unique(meta$condition)) < 2) {
      return(
        tags$p(
          style = "color: #b45309; font-weight: bold;",
          "Assign samples to at least two different conditions."
        )
      )
    }

    tags$p(
      style = "color: #15803d; font-weight: bold;",
      "All samples are assigned. Your metadata table is ready to download."
    )
  })

  output$download_metadata <- downloadHandler(
    filename = function() {
      paste0("sample_metadata_", Sys.Date(), ".csv")
    },
    content = function(file) {
      meta <- metadata()

      validate(
        need(all(meta$condition != ""), "Assign a condition to every sample before downloading."),
        need(length(unique(meta$condition)) >= 2,
             "At least two different conditions must be represented.")
      )

      write.csv(meta, file, row.names = FALSE)
    }
  )
}

shinyApp(ui = ui, server = server)
