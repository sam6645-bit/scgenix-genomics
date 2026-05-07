server_motif <- function(input, output, session, results) {

  observeEvent(input$run_logo, {

    req(input$query_logo, input$proteomes_logo)

    results$logo_results_full <- NULL
    results$logo_heatmap <- NULL
    results$logo_file <- NULL

    motif_text <- trimws(input$motif_input)

    if (nchar(motif_text) == 0) {
      output$logo_status <- renderText("Please enter motif sequence")
      return()
    }

    output$logo_status <- renderText("Running Motif Analysis...")

    output_win <- prepare_output_dir(SEQFORGE_LOGO_OUTPUT_DIR)

    fasta_extract_win <- extract_uploaded_archive(
      input$proteomes_logo,
      file.path(output_win, "fasta_input")
    )
    query_extract_win <- extract_uploaded_archive(
      input$query_logo,
      file.path(output_win, "query_input")
    )

    output_wsl <- to_wsl(output_win)
    fasta_dir_wsl <- to_wsl(fasta_extract_win)
    query_wsl <- to_wsl(query_extract_win)

    cmd <- paste(
      "wsl --cd", shQuote(output_wsl),
      "bash -c",
      shQuote(paste(
        "source ~/miniconda3/etc/profile.d/conda.sh &&",
        "conda activate seqforge &&",
        "seqforge makedb -f", shQuote(fasta_dir_wsl), "-o", shQuote(output_wsl),
        "&&",
        "seqforge query",
        "-q", shQuote(query_wsl),
        "-d", shQuote(output_wsl),
        "-o", shQuote(output_wsl),
        "--min-perc", input$identity_logo,
        "--min-cov", input$coverage_logo,
        "--evalue", input$evalue_logo,
        "--motif", shQuote(motif_text),
        "--fasta-directory", shQuote(fasta_dir_wsl),
        "--visualize"
      ))
    )

    withProgress(message = "Running Motif Mining", value = 0, {

      incProgress(0.3)
      system(cmd)

      extract_cmd <- paste(
        "wsl --cd", shQuote(output_wsl),
        "bash -c",
        shQuote(paste(
          "source ~/miniconda3/etc/profile.d/conda.sh &&",
          "conda activate seqforge &&",
          "seqforge extract",
          "-c all_results.csv",
          "-f", shQuote(fasta_dir_wsl),
          "-o aligned_sequences.fasta"
        ))
      )

      system(extract_cmd)

      contig_cmd <- paste(
        "wsl --cd", shQuote(output_wsl),
        "bash -c",
        shQuote(paste(
          "source ~/miniconda3/etc/profile.d/conda.sh &&",
          "conda activate seqforge &&",
          "seqforge extract-contig",
          "-c all_results.csv",
          "-f", shQuote(fasta_dir_wsl),
          "-o contigs.fasta"
        ))
      )

      system(contig_cmd)

      matrix_cmd <- paste(
        "wsl --cd", shQuote(output_wsl),
        "bash -c",
        shQuote(paste(
          "source ~/miniconda3/etc/profile.d/conda.sh &&",
          "conda activate seqforge &&",
          "seqforge fasta-metrics",
          "-f", shQuote(fasta_dir_wsl),
          "-o", shQuote(paste0(output_wsl, "/fasta_metrics_summary.csv"))
        ))
      )

      system(matrix_cmd)

      incProgress(1)
    })

    results_file <- file.path(output_win, "all_results.csv")
    heatmap_file <- file.path(output_win, "query_identity_heatmap.png")

    logo_files <- list.files(
      output_win,
      pattern = "logo.*\\.png$",
      full.names = TRUE
    )

    if (file.exists(results_file)) {
      results$logo_results_full <- data.table::fread(results_file)
    }

    if (file.exists(heatmap_file)) {
      results$logo_heatmap <- heatmap_file
    }

    if (length(logo_files) > 0) {
      results$logo_file <- logo_files[1]
    }

    if (is.null(results$logo_results_full)) {
      log_msg <- read_log_excerpt(file.path(output_win, "seqforge_query.log"))
      if (is.null(log_msg)) {
        log_msg <- read_log_excerpt(file.path(output_win, "seqforge_makedb.log"))
      }

      if (is.null(log_msg)) {
        log_msg <- "SeqForge did not generate all_results.csv. Check seqforge logs in the output folder."
      }

      output$logo_status <- renderText(paste("Motif analysis failed.", log_msg, sep = "\n\n"))
      return()
    }

    output$logo_status <- renderText("Motif Analysis Completed Successfully")

  }, ignoreInit = TRUE)

  logo_filtered_data <- reactive({

    req(results$logo_results_full)

    df <- results$logo_results_full

    df$evalue <- as.numeric(df$evalue)

    df <- df[
      df$pident >= input$identity_logo &
        df$query_coverage >= input$coverage_logo &
        df$evalue <= as.numeric(as.character(input$evalue_logo)),
    ]

    df
  })

  output$logo_table <- renderDT({

    req(results$logo_results_full)

    df_full <- results$logo_results_full
    df_full$evalue <- as.numeric(df_full$evalue)

    if (input$logo_table_mode == "Filtered") {

      df_full <- df_full[
        df_full$pident >= input$identity_logo &
          df_full$query_coverage >= input$coverage_logo &
          df_full$evalue <= as.numeric(as.character(input$evalue_logo)),
      ]

    }

    datatable(
      df_full,
      options = list(pageLength = 10, scrollX = TRUE),
      rownames = FALSE
    )
  })

  output$logo_heatmap <- renderPlot({

    req(results$logo_results_full)

    df <- results$logo_results_full

    df$evalue <- as.numeric(df$evalue)

    df$query  <- df$query_file_name
    df$genome <- df$database

    df <- df[
      df$pident >= input$identity_logo &
        df$query_coverage >= input$coverage_logo &
        df$evalue <= as.numeric(as.character(input$evalue_logo)),
    ]

    if (nrow(df) == 0) {
      showNotification("No hits match current filters", type = "warning")
      return(NULL)
    }

    df_avg <- df %>%
      group_by(query, genome) %>%
      summarise(pident = max(pident), .groups = "drop")

    all_pairs <- expand.grid(
      query = unique(df$query),
      genome = unique(df$genome)
    )

    df_full <- merge(all_pairs, df_avg, all.x = TRUE)
    df_full$pident[is.na(df_full$pident)] <- 0

    mat <- reshape2::dcast(
      df_full,
      query ~ genome,
      value.var = "pident"
    )

    rownames(mat) <- mat$query
    mat <- as.matrix(mat[, -1])

    vals <- mat[mat > 0]

    if (length(vals) == 0) return(NULL)

    min_val <- min(vals)
    max_val <- max(vals)

    if (min_val == max_val) {
      max_val <- min_val + 0.01
    }

    breaks <- seq(min_val, max_val, length.out = 100)

    pheatmap(
      mat,
      color = colorRampPalette(c(
        "#FFFF00", "#FFA500", "#FF0000", "#800080", "#0000FF"
      ))(99),
      breaks = breaks,
      cluster_rows = FALSE,
      cluster_cols = FALSE,
      show_colnames = TRUE,
      show_rownames = TRUE,
      border_color = "grey90",
      main = "Motif Query Hits (% Identity)"
    )
  })

  output$sequence_logo <- renderPlot({
    req(results$logo_file)

    grid.raster(readPNG(results$logo_file))
  })

  output$download_logo_csv <- downloadHandler(
    filename = function() {
      "logo_results.csv"
    },
    content = function(file) {
      req(results$logo_results_full)
      write.csv(results$logo_results_full, file, row.names = FALSE)
    }
  )

  output$download_logo_heatmap <- downloadHandler(
    filename = function() {
      "logo_heatmap.png"
    },
    content = function(file) {

      req(results$logo_results_full)

      df <- results$logo_results_full
      df$evalue <- as.numeric(df$evalue)

      df$query  <- df$query_file_name
      df$genome <- df$database

      df <- df[
        df$pident >= input$identity_logo &
          df$query_coverage >= input$coverage_logo &
          df$evalue <= as.numeric(as.character(input$evalue_logo)),
      ]

      if (nrow(df) == 0) return(NULL)

      df_avg <- df %>%
        group_by(query, genome) %>%
        summarise(pident = max(pident), .groups = "drop")

      all_pairs <- expand.grid(
        query = sort(unique(df$query)),
        genome = sort(unique(df$genome))
      )

      df_full <- merge(all_pairs, df_avg, all.x = TRUE)
      df_full$pident[is.na(df_full$pident)] <- 0

      mat <- reshape2::dcast(
        df_full,
        query ~ genome,
        value.var = "pident"
      )

      rownames(mat) <- mat$query
      mat <- as.matrix(mat[, -1])

      vals <- mat[mat > 0]
      if (length(vals) == 0) return(NULL)

      min_val <- min(vals)
      max_val <- max(vals)
      if (min_val == max_val) max_val <- min_val + 0.01

      breaks <- seq(min_val, max_val, length.out = 100)

      png(file, width = 1200, height = 800)

      pheatmap(
        mat,
        color = colorRampPalette(c(
          "#FFFF00", "#FFA500", "#FF0000", "#800080", "#0000FF"
        ))(99),
        breaks = breaks,
        cluster_rows = FALSE,
        cluster_cols = FALSE,
        show_colnames = TRUE,
        show_rownames = TRUE,
        border_color = "grey90",
        main = "Motif Query Hits (% Identity)"
      )

      dev.off()
    }
  )

  output$download_logo_png <- downloadHandler(
    filename = function() {
      "motif_logo.png"
    },
    content = function(file) {

      logo_file <- list.files(
        SEQFORGE_LOGO_OUTPUT_DIR,
        pattern = "logo.*\\.png$",
        full.names = TRUE
      )

      if (length(logo_file) > 0) {
        file.copy(logo_file[1], file)
      }

    }
  )

  output$download_matrix_logo <- downloadHandler(

    filename = function() {
      "logo_fasta_metrics.csv"
    },

    content = function(file) {

      matrix_file <- file.path(SEQFORGE_LOGO_OUTPUT_DIR, "fasta_metrics_summary.csv")

      if (file.exists(matrix_file)) {
        file.copy(matrix_file, file)
      }

    }
  )

  output$download_seq_logo <- downloadHandler(
    filename = function() {
      "aligned_sequences.fasta"
    },
    content = function(file) {

      path <- file.path(SEQFORGE_LOGO_OUTPUT_DIR, "aligned_sequences.fasta")

      if (file.exists(path)) {
        file.copy(path, file)
      }

    }
  )

  output$download_contig_logo <- downloadHandler(
    filename = function() {
      "contigs.fasta"
    },
    content = function(file) {

      path <- file.path(SEQFORGE_LOGO_OUTPUT_DIR, "contigs.fasta")

      if (file.exists(path)) {
        file.copy(path, file)
      }

    }
  )
}
