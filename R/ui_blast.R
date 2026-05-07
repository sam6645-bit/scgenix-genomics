ui_blast_tab <- tabPanel(
  "Sequence Alignment Analysis",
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
        p("Upload genome and query (Gene) datasets for comparative sequence alignment."),
        fileInput("genomes_blast", "Upload Genomes Folder (ZIP)", accept = c(".zip", ".tar", ".tar.gz")),
        fileInput("query_blast", "Upload Query Folder (ZIP)", accept = c(".zip", ".tar", ".tar.gz"))
      ),

      wellPanel(
        h4("Analysis Parameters"),
        sliderInput("identity_blast", "Minimum Percent Identity Threshold", min = 0, max = 100, value = 90),
        sliderInput("coverage_blast", "Minimum Query Coverage Threshold", min = 0, max = 100, value = 75),
        selectInput("evalue_blast", "E-value Threshold", choices = c("1e-1", "1e-3", "1e-5", "1e-10", "1e-20"), selected = "1e-5")
      ),

      radioButtons("blast_table_mode", "Table View", choices = c("Filtered", "Raw"), selected = "Filtered", inline = TRUE),
      br(),
      actionButton("run_blast", "Run Analysis", class = "btn-primary")
    ),

    mainPanel(
      h3("Alignment Results"),
      p("This module performs comparative sequence alignment and summarizes homologous matches."),
      hr(),
      verbatimTextOutput("blast_status"),

      tags$details(
        class = "result-box collapsible",
        open = TRUE,
        tags$summary(tags$span(class = "arrow"), tags$b("Alignment Result Table")),
        br(),
        DTOutput("blast_table"),
        downloadButton("download_blast_csv", "Download Alignment Results")
      ),

      tags$details(
        class = "result-box collapsible",
        tags$summary(tags$span(class = "arrow"), tags$b("Alignment Identity Heatmap")),
        br(),
        plotOutput("blast_heatmap"),
        downloadButton("download_blast_heatmap", "Download Heatmap")
      ),

      tags$details(
        class = "result-box collapsible",
        tags$summary(tags$span(class = "arrow"), tags$b("Extracted Sequence Data")),
        br(),
        downloadButton("download_seq_blast", "Download Aligned Sequences"),
        downloadButton("download_contig_blast", "Download Full Contigs"),
        downloadButton("download_matrix_blast", "Download FASTA Metrics")
      )
    )
  )
)
