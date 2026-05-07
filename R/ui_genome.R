ui_genome_tab <- tabPanel(
  "Genome Visualization",
  sidebarLayout(
    sidebarPanel(
      fileInput(
        "fna_file",
        "Upload FASTA / FNA File",
        accept = c(".fna", ".fa", ".fasta")
      ),

      fileInput(
        "gff_file",
        "Upload GFF / GFF3 File",
        accept = c(".gff", ".gff3")
      ),

      fileInput(
        "links_file",
        "Upload Links / PAF File (optional)",
        accept = c(".csv", ".tsv", ".tab", ".txt", ".paf")
      ),

      hr(),

      uiOutput("feature_type_ui"),

      selectInput(
        "color_mode",
        "Color Genes By",
        choices = c("name", "strand", "type", "source", "highlight"),
        selected = "name"
      ),

      textInput("gene_search", "Highlight Gene / Feature Name"),

      checkboxInput("show_seq_labels",  "Show Genome (Bin) Labels", TRUE),
      checkboxInput("show_gene_labels", "Show Gene Labels (tags)", FALSE),
      checkboxInput("sync_genomes",     "Align Genomes by Links (sync)", FALSE),

      sliderInput("gene_size", "Gene Size", min = 2, max = 8, value = 5),
      sliderInput("seq_size", "Sequence Line Size", min = 1, max = 5, value = 3),

      hr(),

      numericInput("zoom_start", "Zoom Start", value = NA),
      numericInput("zoom_end", "Zoom End", value = NA),

      hr(),

      actionButton("run_app", "Run Visualization", class = "btn-primary")
    ),

    mainPanel(
      tags$div(
        class = "result-box",
        tags$details(
          open = TRUE,
          tags$summary(tags$strong("Genome Structure Plot")),
          br(),
          downloadButton("download_plot", "Download Genome Plot"),
          br(), br(),
          plotOutput("genomePlot", height = "700px")
        )
      ),

      br(),

      tags$div(
        class = "result-box",
        tags$details(
          tags$summary(tags$strong("Genomic Feature Table")),
          br(),
          downloadButton("download_genes", "Download Genes Table"),
          br(), br(),
          DTOutput("genesTable")
        )
      ),

      br(),

      tags$div(
        class = "result-box",
        tags$details(
          tags$summary(tags$strong("Sequence Table")),
          br(),
          downloadButton("download_seqs", "Download Sequences Table"),
          br(), br(),
          DTOutput("seqsTable")
        )
      ),

      br(),

      tags$div(
        class = "result-box",
        tags$details(
          tags$summary(tags$strong("Sequence ID Match Check")),
          br(),
          downloadButton("download_idcheck", "Download ID Match Table"),
          br(), br(),
          DTOutput("idCheckTable")
        )
      )
    )
  )
)
