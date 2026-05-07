ui_motif_tab <- tabPanel(
  "Motif Discovery & Logo Analysis",
  sidebarLayout(
    sidebarPanel(
      wellPanel(
        div(
          style = "display:flex; align-items:center; gap:6px;",

          h4("Input Data", style = "margin:0;"),

          tags$span(
            class = "info-icon",
            "i",

            tags$span(
              class = "info-tooltip",
              "Maximum upload size: 400 MB. Upload compressed ZIP folders for best performance."
            )
          )
        ),
        p("Upload proteome and query (protein) datasets for motif discovery and sequence logo generation."),
        fileInput("proteomes_logo", "Upload Proteomes Folder (ZIP)", accept = c(".zip", ".tar", ".tar.gz")),
        fileInput("query_logo", "Upload Query Folder (ZIP)", accept = c(".zip", ".tar", ".tar.gz"))
      ),

      wellPanel(
        h4("Analysis Parameters"),
        sliderInput("identity_logo", "Minimum Percent Identity Threshold", min = 0, max = 100, value = 90),
        sliderInput("coverage_logo", "Minimum Query Coverage Threshold", min = 0, max = 100, value = 75),
        selectInput("evalue_logo", "E-value Threshold", choices = c("1e-1", "1e-3", "1e-5", "1e-10", "1e-20"), selected = "1e-5")
      ),

      radioButtons("logo_table_mode", "Table View", choices = c("Filtered", "Raw"), selected = "Filtered", inline = TRUE),

      wellPanel(
        h4("Motif Parameters"),
        textAreaInput("motif_input", "Enter Motif Sequence(s)", rows = 3)
      ),

      br(),
      actionButton("run_logo", "Run Analysis", class = "btn-primary")
    ),

    mainPanel(
      h3("Motif Analysis Results"),
      p("This module identifies conserved motifs and generates sequence logo visualizations."),
      hr(),
      verbatimTextOutput("logo_status"),

      tags$details(
        class = "result-box collapsible",
        open = TRUE,
        tags$summary(tags$span(class = "arrow"), tags$b("Motif Result Table")),
        br(),
        DTOutput("logo_table"),
        downloadButton("download_logo_csv", "Download Results")
      ),

      tags$details(
        class = "result-box collapsible",
        tags$summary(tags$span(class = "arrow"), tags$b("Motif Identity Heatmap")),
        br(),
        plotOutput("logo_heatmap"),
        downloadButton("download_logo_heatmap", "Download Heatmap")
      ),

      tags$details(
        class = "result-box collapsible",
        tags$summary(tags$span(class = "arrow"), tags$b("Sequence Logo Visualization")),
        br(),
        plotOutput("sequence_logo"),
        downloadButton("download_logo_png", "Download Sequence Logo")
      ),

      tags$details(
        class = "result-box collapsible",
        tags$summary(tags$span(class = "arrow"), tags$b("Extracted Sequence Data")),
        br(),
        downloadButton("download_seq_logo", "Download Aligned Sequences"),
        downloadButton("download_contig_logo", "Download Full Contigs"),
        downloadButton("download_matrix_logo", "Download FASTA Metrics")
      )
    )
  )
)
