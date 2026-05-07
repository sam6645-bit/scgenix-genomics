library(shiny)
ui_coverage_tab <- tabPanel(
  "Coverage Analysis",

  sidebarLayout(

    sidebarPanel(

      wellPanel(
        h4("Input Data"),
        fileInput(
          "cov_tracks",
          "Upload Track Files (multiple)",
          multiple = TRUE,
          accept = c(".bw", ".bigWig", ".bigwig", ".bam", ".bedgraph", ".bg", ".txt", ".xlsx")
        ),
        selectInput(
          "cov_format",
          "Track Format",
          choices = c("bw", "bam", "bedgraph", "txt", "xlsx"),
          selected = "bw"
        ),
        fileInput(
          "cov_gtf",
          "Upload GTF / GFF (for gene / transcript track)",
          accept = c(".gtf", ".gff", ".gff3")
        ),
        fileInput(
          "cov_peak",
          "Upload Peak BED (optional)",
          accept = c(".bed", ".narrowPeak", ".broadPeak")
        ),
        fileInput(
          "cov_meta",
          "Upload Sample Metadata CSV (optional)",
          accept = c(".csv", ".tsv")
        )
      ),

      wellPanel(
        h4("Genomic Region"),
        textInput("cov_chr",   "Chromosome", value = "chr14"),
        numericInput("cov_start",  "Start",  value = 21677306, min = 1),
        numericInput("cov_end",    "End",    value = 21737601, min = 1),
        numericInput("cov_extend", "Extend (bp)", value = 2000, min = 0)
      ),

      wellPanel(
        h4("Plot Options"),
        radioButtons(
          "cov_plot_type", "Layout",
          choices = c("facet", "joint"),
          selected = "facet", inline = TRUE
        ),
        radioButtons(
          "cov_range_pos", "Range Label Position",
          choices = c("out", "in"),
          selected = "out", inline = TRUE
        ),
        textInput("cov_color", "Color (name, hex, or 'auto')", value = "auto")
      ),

      wellPanel(
        h4("Annotation Tracks"),
        checkboxInput("cov_show_gene",       "Gene track (geom_gene)",             TRUE),
        checkboxInput("cov_show_transcript", "Transcript track (geom_transcript)", FALSE),
        checkboxInput("cov_show_peak",       "Peak track (geom_peak)",             FALSE),
        checkboxInput("cov_show_gc",         "GC track (geom_gc)",                 FALSE),
        checkboxInput("cov_show_ideogram",   "Chromosome ideogram (geom_ideogram)", FALSE),
        textInput("cov_genome", "Reference Genome (hg19, hg38, mm10, ...)", value = "hg19")
      ),

      br(),
      actionButton("run_coverage", "Generate Coverage Plot", class = "btn-primary")
    ),

    mainPanel(

      h3("Coverage Analysis Results"),
      hr(),

      div(
        class = "status-card",
        h4("Analysis Status"),
        verbatimTextOutput("cov_status")
      ),

      br(),

      tags$div(
        class = "result-box",
        tags$details(
          open = TRUE,
          tags$summary(tags$strong("Coverage + Annotation Plot")),
          br(),
          downloadButton("download_cov_plot", "Download Plot"),
          br(), br(),
          plotOutput("cov_plot", height = "650px")
        )
      ),

      br(),

      tags$div(
        class = "result-box",
        tags$details(
          tags$summary(tags$strong("Track Data Table")),
          br(),
          downloadButton("download_track_table", "Download Track CSV"),
          br(), br(),
          DTOutput("track_table")
        )
      ),

      tags$div(
        class = "result-box",
        tags$details(
          tags$summary(tags$strong("Gene Annotation Table")),
          br(),
          downloadButton("download_annotation_table", "Download Annotation CSV"),
          br(), br(),
          DTOutput("annotation_table")
        )
      )

    )
  )
)


