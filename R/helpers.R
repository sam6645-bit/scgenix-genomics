APP_DATA_ROOT <- local({
  base_dir <- Sys.getenv("LOCALAPPDATA", unset = "")
  if (!nzchar(base_dir)) {
    base_dir <- tempdir()
  }

  normalizePath(
    file.path(base_dir, "SCGenix"),
    winslash = "/",
    mustWork = FALSE
  )
})

APP_DATA_DIR <- file.path(APP_DATA_ROOT, "app_data")
dir.create(APP_DATA_DIR, recursive = TRUE, showWarnings = FALSE)

SEQFORGE_BLAST_OUTPUT_DIR <- file.path(APP_DATA_DIR, "shiny_seqforge_blast_output")
SEQFORGE_LOGO_OUTPUT_DIR  <- file.path(APP_DATA_DIR, "shiny_seqforge_logo_output")

prepare_output_dir <- function(path) {
  if (dir.exists(path)) {
    unlink(path, recursive = TRUE, force = TRUE)
  }

  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  normalizePath(path, winslash = "/", mustWork = TRUE)
}

extract_uploaded_archive <- function(upload, target_dir) {
  ext <- tolower(tools::file_ext(upload$name))
  dir.create(target_dir, recursive = TRUE, showWarnings = FALSE)

  if (ext == "zip") {
    unzip(upload$datapath, exdir = target_dir)
  } else if (ext %in% c("tar", "gz", "tgz")) {
    utils::untar(upload$datapath, exdir = target_dir)
  } else {
    file.copy(
      from = upload$datapath,
      to = file.path(target_dir, upload$name),
      overwrite = TRUE
    )
  }

  files <- list.files(target_dir, recursive = TRUE, full.names = TRUE)
  fasta_ext <- c("fa", "fasta", "fna", "faa", "ffn", "fas", "fsa")
  fasta_files <- files[tolower(tools::file_ext(files)) %in% fasta_ext]

  if (!length(fasta_files)) {
    stop(
      paste0(
        "No FASTA-like files were found in uploaded file: ",
        upload$name
      )
    )
  }

  normalizePath(target_dir, winslash = "/", mustWork = TRUE)
}

read_log_excerpt <- function(log_path, n = 20) {
  if (!file.exists(log_path)) {
    return(NULL)
  }

  lines <- readLines(log_path, warn = FALSE)
  if (!length(lines)) {
    return(NULL)
  }

  paste(utils::tail(lines, n), collapse = "\n")
}

nice_theme <- function() {
  theme_minimal(base_size = 13) +
    theme(
      plot.title = element_text(face = "bold", size = 16, color = "#1f2937"),
      plot.subtitle = element_text(size = 11, color = "#6b7280"),
      axis.title = element_text(face = "bold", color = "#374151"),
      axis.text = element_text(color = "#374151"),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "#e5e7eb"),
      plot.margin = margin(10, 10, 10, 10),
      legend.title = element_text(face = "bold"),
      legend.text = element_text(size = 10)
    )
}

safe_load_bw <- function(bw_path, chr, start_pos, end_pos) {
  region_txt <- paste0(chr, ":", start_pos, "-", end_pos)

  tryCatch({
    df <- LoadTrackFile(
      track.file = bw_path,
      format = "bw",
      region = region_txt
    )

    if (is.null(df) || nrow(df) == 0) return(NULL)

    df$group <- "Coverage"
    df
  }, error = function(e) {
    NULL
  }, warning = function(w) {
    NULL
  })
}

safe_load_gtf <- function(gtf_path, chr, start_pos, end_pos) {
  gtf <- import(gtf_path)

  region_gr <- GRanges(
    seqnames = chr,
    ranges = IRanges(start = start_pos, end = end_pos)
  )

  gtf_sub <- subsetByOverlaps(gtf, region_gr, ignore.strand = TRUE)
  gtf_df <- as.data.frame(gtf_sub)

  if (nrow(gtf_df) == 0) return(gtf_df)

  if ("type" %in% names(gtf_df)) {
    keep_types <- c("gene", "transcript", "exon", "CDS")
    tmp <- gtf_df[gtf_df$type %in% keep_types, , drop = FALSE]
    if (nrow(tmp) > 0) gtf_df <- tmp
  }

  if ("gene_name" %in% names(gtf_df)) {
    gtf_df$feature_label <- gtf_df$gene_name
  } else if ("gene_id" %in% names(gtf_df)) {
    gtf_df$feature_label <- gtf_df$gene_id
  } else if ("transcript_id" %in% names(gtf_df)) {
    gtf_df$feature_label <- gtf_df$transcript_id
  } else {
    gtf_df$feature_label <- paste0("feature_", seq_len(nrow(gtf_df)))
  }

  gtf_df$feature_label[is.na(gtf_df$feature_label) | gtf_df$feature_label == ""] <-
    paste0("feature_", which(is.na(gtf_df$feature_label) | gtf_df$feature_label == ""))

  labs_keep <- unique(gtf_df$feature_label)
  if (length(labs_keep) > 15) {
    gtf_df <- gtf_df[gtf_df$feature_label %in% labs_keep[1:15], , drop = FALSE]
  }

  gtf_df$track_y <- as.numeric(factor(gtf_df$feature_label))
  gtf_df$midpoint <- (gtf_df$start + gtf_df$end) / 2

  gtf_df
}

to_wsl <- function(win_path) {
  system(
    paste("wsl wslpath -a", shQuote(normalizePath(win_path))),
    intern = TRUE
  )
}

clean_seq_id <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- sub("^>", "", x)
  x <- sub(" .*$", "", x)
  x <- sub("\t.*$", "", x)
  x
}

parse_gff_name <- function(df) {
  if ("Name" %in% names(df)) return(as.character(df$Name))
  if ("gene" %in% names(df)) return(as.character(df$gene))
  if ("gene_name" %in% names(df)) return(as.character(df$gene_name))
  if ("locus_tag" %in% names(df)) return(as.character(df$locus_tag))
  if ("ID" %in% names(df)) return(as.character(df$ID))
  paste0("feature_", seq_len(nrow(df)))
}

# Map a short genome label (as typed in the Coverage tab) to the matching
# BSgenome.* package name. Used by server_coverage.R for geom_gc(bs.fa.seq = ...).
# Unknown labels fall through to "BSgenome.<label>" so installed packages with
# that naming still resolve via requireNamespace().
bsgenome_for <- function(genome) {
  key <- tolower(trimws(as.character(genome)))
  switch(
    key,
    "hg19"    = "BSgenome.Hsapiens.UCSC.hg19",
    "hg38"    = "BSgenome.Hsapiens.UCSC.hg38",
    "grch37"  = "BSgenome.Hsapiens.UCSC.hg19",
    "grch38"  = "BSgenome.Hsapiens.UCSC.hg38",
    "mm9"     = "BSgenome.Mmusculus.UCSC.mm9",
    "mm10"    = "BSgenome.Mmusculus.UCSC.mm10",
    "mm39"    = "BSgenome.Mmusculus.UCSC.mm39",
    "grcm38"  = "BSgenome.Mmusculus.UCSC.mm10",
    "grcm39"  = "BSgenome.Mmusculus.UCSC.mm39",
    "rn6"     = "BSgenome.Rnorvegicus.UCSC.rn6",
    "rn7"     = "BSgenome.Rnorvegicus.UCSC.rn7",
    "dm6"     = "BSgenome.Dmelanogaster.UCSC.dm6",
    "ce11"    = "BSgenome.Celegans.UCSC.ce11",
    "danrer11"= "BSgenome.Drerio.UCSC.danRer11",
    "saccer3" = "BSgenome.Scerevisiae.UCSC.sacCer3",
    paste0("BSgenome.", genome)
  )
}
