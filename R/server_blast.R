server_blast <- function(input, output, session, results) {

  observeEvent(input$run_blast, {

    req(input$query_blast, input$genomes_blast)

    results$blast_results_full <- NULL
    results$blast_heatmap <- NULL

    output$blast_status <- renderText("Running BLAST...")

    output_win <- prepare_output_dir(SEQFORGE_BLAST_OUTPUT_DIR)

    genome_input_win <- extract_uploaded_archive(
      input$genomes_blast,
      file.path(output_win, "genome_input")
    )
    query_input_win <- extract_uploaded_archive(
      input$query_blast,
      file.path(output_win, "query_input")
    )

    output_wsl <- to_wsl(output_win)
    genome_wsl <- to_wsl(genome_input_win)
    query_wsl <- to_wsl(query_input_win)

    cmd <- paste(
      "wsl --cd", shQuote(output_wsl),
      "bash -c",
      shQuote(paste(
        "source ~/miniconda3/etc/profile.d/conda.sh &&",
        "conda activate seqforge &&",
        "seqforge makedb -f", shQuote(genome_wsl), "-o", shQuote(output_wsl),
        "&&",
        "seqforge query",
        "-q", shQuote(query_wsl),
        "-d", shQuote(output_wsl),
        "-o", shQuote(output_wsl),
        "--min-perc", input$identity_blast,
        "--min-cov", input$coverage_blast,
        "--evalue", input$evalue_blast,
        "-N",
        "--visualize"
      ))
    )

    withProgress(message = "Running SeqForge BLAST", value = 0, {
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
          "-f", shQuote(genome_wsl),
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
          "-f", shQuote(genome_wsl),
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
          "-f", shQuote(genome_wsl),
          "-o", shQuote(paste0(output_wsl, "/fasta_metrics_summary.csv"))
        ))
      )

      system(matrix_cmd)
      incProgress(1)
    })

    results_file <- file.path(output_win, "all_results.csv")
    heatmap_file <- file.path(output_win, "query_identity_heatmap.png")

    if (file.exists(results_file)) {
      results$blast_results_full <- data.table::fread(results_file)
    }

    if (file.exists(heatmap_file)) {
      results$blast_heatmap <- heatmap_file
    }

    if (is.null(results$blast_results_full)) {
      log_msg <- read_log_excerpt(file.path(output_win, "seqforge_query.log"))
      if (is.null(log_msg)) {
        log_msg <- read_log_excerpt(file.path(output_win, "seqforge_makedb.log"))
      }

      if (is.null(log_msg)) {
        log_msg <- "SeqForge did not generate all_results.csv. Check seqforge logs in the output folder."
      }

      output$blast_status <- renderText(paste("BLAST failed.", log_msg, sep = "\n\n"))
      return()
    }

    output$blast_status <- renderText("BLAST Completed Successfully")

  }, ignoreInit = TRUE)

  blast_filtered_data <- reactive({

    req(results$blast_results_full)

    df <- results$blast_results_full

    df$evalue <- as.numeric(df$evalue)

    df <- df[
      df$pident >= input$identity_blast &
        df$query_coverage >= input$coverage_blast &
        df$evalue <= as.numeric(as.character(input$evalue_blast)),
    ]

    df
  })

  output$blast_table <- renderDT({

    req(results$blast_results_full)

    df_full <- results$blast_results_full
    df_full$evalue <- as.numeric(df_full$evalue)

    if (input$blast_table_mode == "Filtered") {

      df_full <- df_full[
        df_full$pident >= input$identity_blast &
          df_full$query_coverage >= input$coverage_blast &
          df_full$evalue <= as.numeric(as.character(input$evalue_blast)),
      ]

    }

    datatable(
      df_full,
      options = list(pageLength = 10, scrollX = TRUE),
      rownames = FALSE
    )
  })

  output$blast_heatmap <- renderPlot({

    req(results$blast_results_full)

    df <- results$blast_results_full

    df$evalue <- as.numeric(df$evalue)

    df$query  <- df$query_file_name
    df$genome <- df$database

    df <- df[
      df$pident >= input$identity_blast &
        df$query_coverage >= input$coverage_blast &
        df$evalue <= as.numeric(as.character(input$evalue_blast)),
    ]

    if (nrow(df) == 0) {
      showNotification("No hits match current filters", type = "warning")
      return(NULL)
    }

    df_avg <- df %>%
      group_by(query, genome) %>%
      summarise(pident = mean(pident), .groups = "drop")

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
      main = "BLAST Query Hits (Avg % Identity)"
    )
  })

  output$download_blast_csv <- downloadHandler(
    filename = function() {
      "blast_results.csv"
    },
    content = function(file) {
      req(results$blast_results_full)
      write.csv(results$blast_results_full, file, row.names = FALSE)
    }
  )

  output$download_blast_heatmap <- downloadHandler(
    filename = function() {
      "blast_heatmap.png"
    },
    content = function(file) {

      req(results$blast_results_full)

      df <- results$blast_results_full
      df$evalue <- as.numeric(df$evalue)

      df$query  <- df$query_file_name
      df$genome <- df$database

      df <- df[
        df$pident >= input$identity_blast &
          df$query_coverage >= input$coverage_blast &
          df$evalue <= as.numeric(as.character(input$evalue_blast)),
      ]

      if (nrow(df) == 0) return(NULL)

      df_avg <- df %>%
        group_by(query, genome) %>%
        summarise(pident = mean(pident), .groups = "drop")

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
        main = "BLAST Query Hits (Avg % Identity)"
      )

      dev.off()
    }
  )

  output$download_matrix_blast <- downloadHandler(

    filename = function() {
      "blast_fasta_metrics.csv"
    },

    content = function(file) {

      matrix_file <- file.path(SEQFORGE_BLAST_OUTPUT_DIR, "fasta_metrics_summary.csv")

      if (file.exists(matrix_file)) {
        file.copy(matrix_file, file)
      }

    }
  )

  output$download_seq_blast <- downloadHandler(
    filename = function() {
      "aligned_sequences.fasta"
    },
    content = function(file) {

      path <- file.path(SEQFORGE_BLAST_OUTPUT_DIR, "aligned_sequences.fasta")

      if (file.exists(path)) {
        file.copy(path, file)
      }

    }
  )

  output$download_contig_blast <- downloadHandler(
    filename = function() {
      "contigs.fasta"
    },
    content = function(file) {

      path <- file.path(SEQFORGE_BLAST_OUTPUT_DIR, "contigs.fasta")

      if (file.exists(path)) {
        file.copy(path, file)
      }

    }
  )
}
