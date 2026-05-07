server_coverage <- function(input, output, session) {

  status_txt <- reactiveVal("Upload tracks and click Generate Coverage Plot.")

  # Stage uploads into a local temp folder using their original filenames.
  # Returns the folder path AND the basenames, because we load tracks by
  # basename from inside setwd(folder) to dodge rtracklayer's URL parser
  # mis-reading Windows "C:/..." paths as protocol="C" (the "Unrecognized
  # protocol C in udcProtNew" warning). Basename paths have no colon, so
  # rtracklayer treats them as local files and never invokes UDC.
  staged_tracks <- reactive({
    req(input$cov_tracks)
    dir <- tempfile("cov_tracks_")
    dir.create(dir, recursive = TRUE)
    for (i in seq_len(nrow(input$cov_tracks))) {
      file.copy(
        input$cov_tracks$datapath[i],
        file.path(dir, input$cov_tracks$name[i]),
        overwrite = TRUE
      )
    }
    list(
      dir   = dir,
      names = input$cov_tracks$name
    )
  })

  sample_meta <- reactive({
    if (!is.null(input$cov_meta)) {
      ext <- tolower(tools::file_ext(input$cov_meta$name))
      df <- if (ext == "tsv") {
        read.table(input$cov_meta$datapath, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
      } else {
        read.csv(input$cov_meta$datapath, stringsAsFactors = FALSE)
      }

      validate(
        need(
          all(c("SampleName") %in% names(df)),
          "Metadata CSV must contain a 'SampleName' column (optionally 'Type' and 'Group')."
        )
      )
      if (!"Type"  %in% names(df)) df$Type  <- df$SampleName
      if (!"Group" %in% names(df)) df$Group <- "Group1"
      df
    } else {
      files <- input$cov_tracks
      if (is.null(files)) return(NULL)
      sn <- tools::file_path_sans_ext(files$name)
      data.frame(
        SampleName = sn,
        Type       = sn,
        Group      = "Group1",
        stringsAsFactors = FALSE
      )
    }
  })

  loaded_data <- eventReactive(input$run_coverage, {
    req(input$cov_tracks, input$cov_gtf)

    validate(
      need(input$cov_end > input$cov_start, "End must be greater than Start.")
    )

    chr_txt <- trimws(input$cov_chr)
    region_txt <- paste0(
      chr_txt, ":",
      as.integer(input$cov_start), "-",
      as.integer(input$cov_end)
    )

    withProgress(message = "Loading tracks via ggcoverage::LoadTrackFile ...", value = 0, {
      incProgress(0.15, detail = "Preparing inputs")
      Sys.sleep(0.2)

      incProgress(0.25, detail = paste("Loading", input$cov_format, "tracks"))

      st <- staged_tracks()
      meta_df <- sample_meta()

      # Run LoadTrackFile with cwd set to the staged folder so we can pass
      # relative basenames (colon-free → bypasses the UDC protocol parser).
      old_wd <- getwd()
      setwd(st$dir)
      on.exit(setwd(old_wd), add = TRUE)

      track_df <- tryCatch({
        LoadTrackFile(
          track.file = st$names,
          format     = input$cov_format,
          region     = region_txt,
          extend     = as.integer(input$cov_extend),
          meta.info  = meta_df
        )
      }, error = function(e) {
        # Fallback path: load BigWig / BedGraph directly with rtracklayer,
        # bypassing LoadTrackFile entirely. This side-steps any remaining
        # udcProtNew issues and still returns a ggcoverage-compatible frame.
        fmt <- tolower(input$cov_format)
        if (!fmt %in% c("bw", "bigwig", "bedgraph", "bg")) {
          status_txt(paste("LoadTrackFile error:", conditionMessage(e)))
          return(NULL)
        }

        parts <- strsplit(region_txt, ":", fixed = TRUE)[[1]]
        rng   <- as.integer(strsplit(parts[2], "-", fixed = TRUE)[[1]])
        ext   <- as.integer(input$cov_extend)
        gr_region <- GenomicRanges::GRanges(
          seqnames = parts[1],
          ranges   = IRanges::IRanges(
            start = max(1L, rng[1] - ext),
            end   = rng[2] + ext
          )
        )

        frames <- lapply(seq_along(st$names), function(i) {
          fn <- st$names[i]
          gr <- tryCatch(
            if (fmt %in% c("bw", "bigwig")) {
              rtracklayer::import.bw(
                rtracklayer::BigWigFile(fn),
                which = gr_region
              )
            } else {
              rtracklayer::import.bedGraph(fn, which = gr_region)
            },
            error = function(e2) NULL
          )
          if (is.null(gr) || length(gr) == 0) return(NULL)

          sn <- tools::file_path_sans_ext(fn)
          row <- meta_df[match(sn, meta_df$SampleName), , drop = FALSE]
          data.frame(
            seqnames = as.character(GenomicRanges::seqnames(gr)),
            start    = as.integer(GenomicRanges::start(gr)),
            end      = as.integer(GenomicRanges::end(gr)),
            score    = as.numeric(gr$score),
            Type     = if (nrow(row)) as.character(row$Type)  else sn,
            Group    = if (nrow(row)) as.character(row$Group) else "Group1",
            stringsAsFactors = FALSE
          )
        })
        frames <- frames[!vapply(frames, is.null, logical(1))]
        if (!length(frames)) {
          status_txt(paste("LoadTrackFile error:", conditionMessage(e)))
          return(NULL)
        }
        status_txt("Loaded tracks via rtracklayer fallback (LoadTrackFile hit UDC error).")
        do.call(rbind, frames)
      })

      validate(
        need(!is.null(track_df), "Could not load any track data for this region.")
      )

      incProgress(0.35, detail = "Parsing GTF annotation")
      gtf_gr <- tryCatch({
        rtracklayer::import.gff(con = input$cov_gtf$datapath, format = "gtf")
      }, error = function(e) {
        tryCatch(
          rtracklayer::import(input$cov_gtf$datapath),
          error = function(e2) NULL
        )
      })

      validate(
        need(!is.null(gtf_gr), "Could not parse GTF/GFF file.")
      )

      incProgress(0.25, detail = "Done.")
      Sys.sleep(0.2)

      if (!is.null(track_df) && !is.null(gtf_gr)) {
        status_txt("Tracks and annotation loaded. Plot generated via ggcoverage::ggcoverage().")
      }

      list(
        track  = track_df,
        gtf_gr = gtf_gr,
        region = region_txt
      )
    })
  })

  output$cov_status <- renderText({
    status_txt()
  })

  build_cov_plot <- reactive({
    dat <- loaded_data()
    req(dat, dat$track)

    color_arg <- if (identical(tolower(trimws(input$cov_color)), "auto")) {
      NULL
    } else {
      input$cov_color
    }

    p <- ggcoverage::ggcoverage(
      data           = dat$track,
      plot.type      = input$cov_plot_type,
      range.position = input$cov_range_pos,
      color          = color_arg
    )

    if (isTRUE(input$cov_show_gene)) {
      p <- p + ggcoverage::geom_gene(gtf.gr = dat$gtf_gr)
    }

    if (isTRUE(input$cov_show_transcript)) {
      p <- p + ggcoverage::geom_transcript(
        gtf.gr        = dat$gtf_gr,
        overlap.style = "tight",
        label.vjust   = 1.5
      )
    }

    if (isTRUE(input$cov_show_peak) && !is.null(input$cov_peak)) {
      p <- p + ggcoverage::geom_peak(bed.file = input$cov_peak$datapath)
    }

    if (isTRUE(input$cov_show_gc) && nzchar(input$cov_genome)) {
      bs_pkg <- bsgenome_for(input$cov_genome)
      if (requireNamespace(bs_pkg, quietly = TRUE)) {
        bs_obj <- getExportedValue(bs_pkg, bs_pkg)
        p <- p + ggcoverage::geom_gc(bs.fa.seq = bs_obj)
      } else {
        showNotification(
          paste0(
            "BSgenome package '", bs_pkg, "' is not installed; GC track skipped. ",
            "Install via: BiocManager::install('", bs_pkg, "')"
          ),
          type = "warning", duration = 8
        )
      }
    }

    if (isTRUE(input$cov_show_ideogram) && nzchar(input$cov_genome)) {
      p <- p + ggcoverage::geom_ideogram(
        genome     = input$cov_genome,
        plot.space = 0
      )
    }

    p
  })

  output$cov_plot <- renderPlot({
    req(build_cov_plot())
    build_cov_plot()
  })

  output$track_table <- renderDT({
    req(loaded_data())
    datatable(
      loaded_data()$track,
      options = list(pageLength = 10, scrollX = TRUE, autoWidth = TRUE, dom = "tip"),
      rownames = FALSE,
      class = "stripe hover compact cell-border"
    )
  })

  output$annotation_table <- renderDT({
    req(loaded_data())
    gtf_df <- as.data.frame(loaded_data()$gtf_gr)

    validate(
      need(nrow(gtf_df) > 0, "No annotation data.")
    )

    show_cols <- intersect(
      c("seqnames", "start", "end", "width", "strand", "type",
        "gene_id", "gene_name", "gene_type",
        "transcript_id", "transcript_name", "transcript_type"),
      names(gtf_df)
    )

    datatable(
      gtf_df[, show_cols, drop = FALSE],
      rownames = FALSE,
      options = list(pageLength = 8, scrollX = TRUE, autoWidth = TRUE, dom = "tip"),
      class = "stripe hover compact cell-border"
    )
  })

  output$download_cov_plot <- downloadHandler(
    filename = function() {
      paste0("ggcoverage_plot_", Sys.Date(), ".png")
    },
    content = function(file) {
      ggsave(
        filename = file,
        plot     = build_cov_plot(),
        width    = 14,
        height   = 8,
        dpi      = 300
      )
    }
  )

  output$download_track_table <- downloadHandler(
    filename = function() {
      paste0("ggcoverage_tracks_", Sys.Date(), ".csv")
    },
    content = function(file) {
      write.csv(loaded_data()$track, file, row.names = FALSE)
    }
  )

  output$download_annotation_table <- downloadHandler(
    filename = function() {
      paste0("ggcoverage_annotation_", Sys.Date(), ".csv")
    },
    content = function(file) {
      gtf_df <- as.data.frame(loaded_data()$gtf_gr)
      write.csv(gtf_df, file, row.names = FALSE)
    }
  )
}
