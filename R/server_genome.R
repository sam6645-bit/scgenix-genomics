server_genome <- function(input, output, session) {

  run_trigger <- eventReactive(input$run_app, {
    req(input$fna_file, input$gff_file)

    withProgress(message = "Processing uploaded files...", value = 0, {
      incProgress(0.2, detail = "Reading FASTA file")
      Sys.sleep(0.2)

      incProgress(0.4, detail = "Reading GFF file")
      Sys.sleep(0.2)

      incProgress(0.7, detail = "Matching IDs and preparing data")
      Sys.sleep(0.2)

      incProgress(1, detail = "Building outputs")
      Sys.sleep(0.2)
    })

    Sys.time()
  })

  fasta_seqs <- reactive({
    run_trigger()
    req(input$fna_file)

    dna <- readDNAStringSet(input$fna_file$datapath)

    validate(
      need(length(dna) > 0, "No sequences were read from the FASTA/FNA file.")
    )

    raw_ids <- names(dna)
    cleaned_ids <- clean_seq_id(raw_ids)

    data.frame(
      seq_id = cleaned_ids,
      raw_seq_id = raw_ids,
      length = as.integer(width(dna)),
      bin_id = cleaned_ids,
      stringsAsFactors = FALSE
    )
  })

  gff_raw <- reactive({
    run_trigger()
    req(input$gff_file)

    gr <- rtracklayer::import(input$gff_file$datapath)
    df <- as.data.frame(gr)

    validate(
      need(nrow(df) > 0, "No annotations were read from the GFF/GFF3 file."),
      need(
        all(c("seqnames", "start", "end", "type") %in% names(df)),
        "GFF file could not be parsed into required annotation fields."
      )
    )

    df$raw_seq_id <- as.character(df$seqnames)
    df$seq_id <- clean_seq_id(df$raw_seq_id)

    df
  })

  links_data <- reactive({
    run_trigger()
    if (is.null(input$links_file)) return(NULL)

    path <- input$links_file$datapath
    ext  <- tolower(tools::file_ext(input$links_file$name))

    df <- tryCatch({
      if (ext == "paf") {
        paf <- read.table(
          path, sep = "\t", header = FALSE,
          stringsAsFactors = FALSE, fill = TRUE,
          comment.char = "", quote = ""
        )
        data.frame(
          seq_id  = as.character(paf$V1),
          start   = as.integer(paf$V3),
          end     = as.integer(paf$V4),
          seq_id2 = as.character(paf$V6),
          start2  = as.integer(paf$V8),
          end2    = as.integer(paf$V9),
          stringsAsFactors = FALSE
        )
      } else if (ext %in% c("tsv", "tab", "txt")) {
        read.table(path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
      } else {
        read.csv(path, stringsAsFactors = FALSE)
      }
    }, error = function(e) {
      showNotification(
        paste("Links file could not be parsed:", conditionMessage(e)),
        type = "error", duration = 8
      )
      NULL
    })

    if (is.null(df)) return(NULL)

    validate(
      need(
        all(c("seq_id", "seq_id2") %in% names(df)),
        "Links file must contain at least 'seq_id' and 'seq_id2' columns (optionally start/end/start2/end2)."
      )
    )

    df$seq_id  <- clean_seq_id(df$seq_id)
    df$seq_id2 <- clean_seq_id(df$seq_id2)

    df
  })

  output$feature_type_ui <- renderUI({
    req(input$gff_file)

    gr <- rtracklayer::import(input$gff_file$datapath)
    df <- as.data.frame(gr)
    types <- sort(unique(as.character(df$type)))
    default_types <- intersect(c("gene", "CDS", "mRNA"), types)

    if (length(default_types) == 0 && length(types) > 0) {
      default_types <- types[1]
    }

    selectInput(
      "feature_type",
      "Feature type",
      choices = types,
      selected = default_types,
      multiple = TRUE
    )
  })

  id_check <- reactive({
    req(fasta_seqs(), gff_raw())

    fasta_ids <- unique(fasta_seqs()$seq_id)
    gff_ids <- unique(gff_raw()$seq_id)
    all_ids <- sort(unique(c(fasta_ids, gff_ids)))

    data.frame(
      seq_id = all_ids,
      in_fasta = all_ids %in% fasta_ids,
      in_gff = all_ids %in% gff_ids,
      stringsAsFactors = FALSE
    )
  })

  output$idCheckTable <- renderDT({
    req(id_check())
    datatable(
      id_check(),
      options = list(pageLength = 15, scrollX = TRUE),
      rownames = FALSE
    )
  })

  genes_data <- reactive({
    req(gff_raw(), fasta_seqs(), input$feature_type)

    df <- gff_raw()

    df <- df %>%
      mutate(
        strand = as.character(strand),
        type = as.character(type),
        source = if ("source" %in% names(df)) as.character(source) else "unknown"
      ) %>%
      filter(type %in% input$feature_type)

    validate(
      need(nrow(df) > 0, "No selected feature types were found in the GFF file.")
    )

    df$name <- parse_gff_name(df)
    df$bin_id <- df$seq_id

    fasta_ids <- unique(fasta_seqs()$seq_id)
    df <- df %>% filter(seq_id %in% fasta_ids)

    validate(
      need(
        nrow(df) > 0,
        paste(
          "No GFF features matched the FASTA sequence names.",
          "Open the 'ID Match Check' tab to compare IDs."
        )
      )
    )

    df %>%
      transmute(
        seq_id = seq_id,
        start = as.integer(start),
        end = as.integer(end),
        strand = strand,
        type = type,
        source = source,
        name = name,
        bin_id = bin_id
      ) %>%
      arrange(seq_id, start, end)
  })

  plot_genes <- reactive({
    req(genes_data())

    df <- genes_data()
    df$highlight <- "Other"

    if (!is.null(input$gene_search) && nzchar(input$gene_search)) {
      hit <- str_detect(df$name, regex(input$gene_search, ignore_case = TRUE))
      df$highlight[hit] <- "Matched"
    }

    df
  })

  build_plot <- reactive({
    req(fasta_seqs(), plot_genes(), input$color_mode)

    seqs_df <- fasta_seqs() %>%
      dplyr::transmute(
        seq_id = seq_id,
        length = length,
        bin_id = bin_id
      )

    genes_df <- plot_genes()
    links_df <- links_data()

    if (nrow(genes_df) > 500 &&
        (is.na(input$zoom_start) || is.na(input$zoom_end))) {
      showNotification(
        paste0(
          nrow(genes_df),
          " genes to plot. Rendering will be dense — set 'Zoom Start' / 'Zoom End' ",
          "to focus on a region (e.g. 0 to 30000)."
        ),
        type = "warning", duration = 8
      )
    }

    p <- gggenomes::gggenomes(
      seqs  = seqs_df,
      genes = genes_df,
      links = links_df
    )

    if (isTRUE(input$sync_genomes) && !is.null(links_df)) {
      p <- p %>% gggenomes::sync()
    }

    p <- p +
      gggenomes::geom_seq(
        linewidth = input$seq_size,
        color = "grey35"
      ) +
      ggplot2::labs(
        title = "Genome Feature Visualization",
        subtitle = "Generated from uploaded FASTA/FNA and GFF/GFF3 files",
        x = "Genomic position",
        y = NULL,
        fill = input$color_mode
      )

    if (!is.null(links_df)) {
      p <- p + gggenomes::geom_link(alpha = 0.4)
    }

    if (isTRUE(input$show_seq_labels)) {
      p <- p + gggenomes::geom_bin_label()
    }

    p <- p + gggenomes::geom_gene(
      ggplot2::aes(fill = .data[[input$color_mode]]),
      size = input$gene_size,
      color = NA
    )

    if (isTRUE(input$show_gene_labels)) {
      p <- p + gggenomes::geom_gene_tag(
        ggplot2::aes(label = name),
        nudge_y = 0.1,
        check_overlap = TRUE
      )
    }

    p <- p +
      ggplot2::theme_minimal(base_size = 13) +
      ggplot2::theme(
        panel.grid.major.y = ggplot2::element_blank(),
        panel.grid.minor = ggplot2::element_blank(),
        axis.title.y = ggplot2::element_blank(),
        axis.text.y = ggplot2::element_blank(),
        axis.ticks.y = ggplot2::element_blank(),
        legend.position = "right",
        legend.title = ggplot2::element_text(face = "bold"),
        plot.title = ggplot2::element_text(face = "bold", size = 16),
        plot.subtitle = ggplot2::element_text(size = 11),
        plot.margin = ggplot2::margin(15, 15, 15, 15)
      )

    if (input$color_mode == "strand") {
      p <- p + ggplot2::scale_fill_manual(
        values = c("+" = "#1f78b4", "-" = "#e31a1c")
      )
    } else if (input$color_mode == "highlight") {
      p <- p + ggplot2::scale_fill_manual(
        values = c("Matched" = "#d95f02", "Other" = "grey75")
      )
    } else if (input$color_mode == "name") {
      nu <- length(unique(genes_df$name))
      if (nu <= 8) {
        p <- p + ggplot2::scale_fill_brewer(
          "Genes", palette = "Dark2", na.value = "cornsilk3"
        )
      } else if (nu <= 12) {
        p <- p + ggplot2::scale_fill_brewer(
          "Genes", palette = "Set3", na.value = "cornsilk3"
        )
      } else if (nu <= 30) {
        p <- p + ggplot2::scale_fill_discrete(
          "Genes", na.value = "cornsilk3"
        )
      } else {
        p <- p +
          ggplot2::scale_fill_discrete("Genes", na.value = "cornsilk3") +
          ggplot2::guides(fill = "none")
      }
    } else {
      fill_vals <- unique(genes_df[[input$color_mode]])
      if (length(fill_vals) >= 2 && length(fill_vals) <= 8) {
        p <- p + ggplot2::scale_fill_brewer(palette = "Set2")
      }
    }

    if (!is.na(input$zoom_start) &&
        !is.na(input$zoom_end) &&
        input$zoom_end > input$zoom_start) {
      p <- p + ggplot2::coord_cartesian(
        xlim = c(input$zoom_start, input$zoom_end)
      )
    }

    p
  })

  output$genomePlot <- renderPlot({
    req(build_plot())
    build_plot()
  }, res = 130)

  output$genesTable <- renderDT({
    req(plot_genes())
    datatable(
      plot_genes(),
      options = list(pageLength = 10, scrollX = TRUE),
      rownames = FALSE
    )
  })

  output$seqsTable <- renderDT({
    req(fasta_seqs())
    datatable(
      fasta_seqs(),
      options = list(pageLength = 10, scrollX = TRUE),
      rownames = FALSE
    )
  })

  output$download_plot <- downloadHandler(
    filename = function() {
      "genome_plot.png"
    },
    content = function(file) {
      png(file, width = 1800, height = 1200, res = 180)
      print(build_plot())
      dev.off()
    }
  )

  output$download_genes <- downloadHandler(
    filename = function() {
      "genes_table.csv"
    },
    content = function(file) {
      write.csv(plot_genes(), file, row.names = FALSE)
    }
  )

  output$download_seqs <- downloadHandler(
    filename = function() {
      "sequences_table.csv"
    },
    content = function(file) {
      write.csv(fasta_seqs(), file, row.names = FALSE)
    }
  )

  output$download_idcheck <- downloadHandler(
    filename = function() {
      "id_match_check.csv"
    },
    content = function(file) {
      write.csv(id_check(), file, row.names = FALSE)
    }
  )
}
