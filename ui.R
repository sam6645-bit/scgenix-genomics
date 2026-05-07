library(shiny)
ui <- navbarPage(
  title = div(
    class = "brand-container",

    tags$img(
      src = "logo.png",
      class = "brand-logo"
    ),

    div(
      class = "brand-text",

      div(
        class = "brand-name",
        HTML("SCGenix &copy;")
      ),

      div(
        class = "brand-subtitle",
        "Integrated Genomic Analysis Platform"
      )
    )
  ),
  header = tags$head(
    tags$link(rel = "stylesheet", type = "text/css", href = "style.css")
  ),
  footer = tags$footer(
    class = "app-footer",
    HTML("&copy; 2026 <b>SCGenix</b> &bull; Developed for Genomic Data Analysis &bull; Built with R Shiny")
  ),

  tabPanel(
    "Sequence Analysis",
    tabsetPanel(
      ui_blast_tab,
      ui_motif_tab
    )
  ),

  ui_coverage_tab,

  ui_genome_tab
)

