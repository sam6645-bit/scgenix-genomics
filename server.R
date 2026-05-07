server <- function(input, output, session) {

  results <- reactiveValues(
    blast_results_full = NULL,
    blast_heatmap      = NULL,
    logo_results_full  = NULL,
    logo_heatmap       = NULL,
    logo_file          = NULL
  )

  server_genome(input, output, session)
  server_coverage(input, output, session)
  server_blast(input, output, session, results)
  server_motif(input, output, session, results)
}
