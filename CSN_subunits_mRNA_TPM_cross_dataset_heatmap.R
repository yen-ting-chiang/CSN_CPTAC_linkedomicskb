################################################################################
# CSN Subunits mRNA Expression (TPM) Cross-Dataset Heatmap (CPTAC)
#
# Input : CPTAC tumor RNA-seq gene FPKM matrices and GENCODE v34 transcript GTF across 10 cohorts.
# Method: Convert log2(FPKM + 1) to nuclear protein-coding TPM (with protein-coding and all-transcript views).
# Output: Cross-cohort TPM heatmaps (TIFF/PDF) and summary CSV tables.
################################################################################

# ==============================================================================
# Section 0: Package Verification and Loading
# ==============================================================================

required_cran <- c("data.table", "ggplot2", "scales", "openxlsx")
missing_cran  <- required_cran[!vapply(required_cran, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_cran) > 0L) {
  stop(
    "Missing required CRAN package(s).\n  Install via: install.packages(c(",
    paste(sprintf('"%s"', missing_cran), collapse = ", "), "))",
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
  library(openxlsx)
  library(grid)
})

HAS_RAGG <- requireNamespace("ragg", quietly = TRUE)
HAS_CURL <- requireNamespace("curl", quietly = TRUE)

# ==============================================================================
# Section 1: Portable Path Resolution and Global Configuration
# ==============================================================================

#' Resolve project root directory portably across macOS, Windows, and Linux
resolve_base_path <- function() {
  is_project_root <- function(dir_path) {
    file.exists(file.path(
      dir_path, "BRCA",
      "BRCA_RNAseq_isoform_FPKM_log2_Tumor.txt"
    ))
  }

  # 1. Current working directory (e.g., opened via .Rproj or setwd())
  if (is_project_root(getwd())) {
    return(normalizePath(getwd(), winslash = "/"))
  }

  # 2. Script directory when invoked via `Rscript <script>.R`
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0L) {
    script_dir <- dirname(sub("^--file=", "", file_arg[1L]))
    if (is_project_root(script_dir)) {
      return(normalizePath(script_dir, winslash = "/"))
    }
  }

  # 3. Active source editor directory when sourced interactively in RStudio
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    ctx_path <- tryCatch(rstudioapi::getSourceEditorContext()$path,
                         error = function(e) "")
    if (nzchar(ctx_path)) {
      script_dir <- dirname(ctx_path)
      if (is_project_root(script_dir)) {
        return(normalizePath(script_dir, winslash = "/"))
      }
    }
  }

  stop(
    "Could not locate CPTAC RNA-seq directories relative to current working ",
    "directory (", getwd(), "). Please open CSN_CPTAC_linkedomicskb.Rproj ",
    "or setwd() to the project root before running this script.",
    call. = FALSE
  )
}

BASE_DIR  <- resolve_base_path()
OUT_ROOT  <- file.path(BASE_DIR, "CSN_subunits_mRNA_TPM_cross_dataset_heatmap")
DIR_NUC   <- file.path(OUT_ROOT, "01_nuclear_protein_coding_TPM")
DIR_PC    <- file.path(OUT_ROOT, "02_protein_coding_TPM")
DIR_ALL   <- file.path(OUT_ROOT, "03_all_transcript_TPM")
DIR_TBL   <- file.path(OUT_ROOT, "tables")
DIR_SAM   <- file.path(DIR_TBL, "per_sample_TPM")
DIR_CACHE <- file.path(OUT_ROOT, "annotation_cache")

invisible(lapply(
  c(OUT_ROOT, DIR_NUC, DIR_PC, DIR_ALL, DIR_TBL, DIR_SAM, DIR_CACHE),
  dir.create,
  recursive    = TRUE,
  showWarnings = FALSE
))

# CPTAC cohorts ordered alphabetically
DATASETS <- sort(c(
  "BRCA", "CCRCC", "COAD", "GBM", "HNSCC",
  "LSCC", "LUAD", "OV", "PDAC", "UCEC"
))

# 10 human CSN subunits ordered top to bottom
CSN_SUBUNITS <- c(
  "GPS1", "COPS2", "COPS3", "COPS4", "COPS5",
  "COPS6", "COPS7A", "COPS7B", "COPS8", "COPS9"
)

# Canonical GRCh38 Ensembl Gene IDs for the 10 human CSN subunits
CANONICAL_CSN_ENSEMBL <- c(
  GPS1   = "ENSG00000169727",
  COPS2  = "ENSG00000166200",
  COPS3  = "ENSG00000141030",
  COPS4  = "ENSG00000138663",
  COPS5  = "ENSG00000121022",
  COPS6  = "ENSG00000168090",
  COPS7A = "ENSG00000111652",
  COPS7B = "ENSG00000144524",
  COPS8  = "ENSG00000198612",
  COPS9  = "ENSG00000172428"
)

# GENCODE v34 basic transcript mapping for all 10 CSN subunits (42 transcripts)
VERIFIED_GENCODE_V34_CSN_TX <- data.table::data.table(
  subunit = c(
    rep("GPS1",   7L),
    rep("COPS2",  3L),
    rep("COPS3",  3L),
    rep("COPS4",  4L),
    rep("COPS5",  2L),
    rep("COPS6",  2L),
    rep("COPS7A", 7L),
    rep("COPS7B", 9L),
    rep("COPS8",  3L),
    rep("COPS9",  2L)
  ),
  gene_id_base = c(
    rep("ENSG00000169727", 7L),
    rep("ENSG00000166200", 3L),
    rep("ENSG00000141030", 3L),
    rep("ENSG00000138663", 4L),
    rep("ENSG00000121022", 2L),
    rep("ENSG00000168090", 2L),
    rep("ENSG00000111652", 7L),
    rep("ENSG00000144524", 9L),
    rep("ENSG00000198612", 3L),
    rep("ENSG00000172428", 2L)
  ),
  transcript_id_v34 = c(
    # GPS1 (ENSG00000169727) - 7 GENCODE v34 basic transcripts
    "ENST00000306823.10", "ENST00000320548.8", "ENST00000392358.6",
    "ENST00000578552.5",  "ENST00000623691.3", "ENST00000623761.3",
    "ENST00000624957.3",
    # COPS2 (ENSG00000166200) - 3 GENCODE v34 basic transcripts
    "ENST00000299259.10", "ENST00000388901.10", "ENST00000542928.5",
    # COPS3 (ENSG00000141030) - 3 GENCODE v34 basic transcripts
    "ENST00000268717.10", "ENST00000439936.6",  "ENST00000539941.6",
    # COPS4 (ENSG00000138663) - 4 GENCODE v34 basic transcripts
    "ENST00000264389.7",  "ENST00000503682.5",  "ENST00000509093.5",
    "ENST00000511653.1",
    # COPS5 (ENSG00000121022) - 2 GENCODE v34 basic transcripts
    "ENST00000357849.9",  "ENST00000517736.5",
    # COPS6 (ENSG00000168090) - 2 GENCODE v34 basic transcripts
    "ENST00000303904.8",  "ENST00000418625.5",
    # COPS7A (ENSG00000111652) - 7 GENCODE v34 basic transcripts
    "ENST00000229251.7",  "ENST00000534877.5",  "ENST00000534947.5",
    "ENST00000538410.5",  "ENST00000539735.5",  "ENST00000543155.6",
    "ENST00000626119.2",
    # COPS7B (ENSG00000144524) - 9 GENCODE v34 basic transcripts
    "ENST00000350033.8",  "ENST00000373608.7",  "ENST00000409091.5",
    "ENST00000409295.5",  "ENST00000410017.5",  "ENST00000410024.5",
    "ENST00000611614.4",  "ENST00000620578.4",  "ENST00000631349.1",
    # COPS8 (ENSG00000198612) - 3 GENCODE v34 basic transcripts
    "ENST00000354371.7",  "ENST00000392008.6",  "ENST00000409334.5",
    # COPS9 (ENSG00000172428) - 2 GENCODE v34 basic transcripts
    "ENST00000307266.7",  "ENST00000607357.2"
  )
)
VERIFIED_GENCODE_V34_CSN_TX[, transcript_id_base := sub("\\.[0-9]+$", "", transcript_id_v34)]

# Canonical 13 human mitochondrial (chrM) protein-coding transcripts (for QC)
CANONICAL_MT_CODING_TX <- c(
  "ENST00000361390", # MT-ND1
  "ENST00000361453", # MT-ND2
  "ENST00000361624", # MT-CO1
  "ENST00000361739", # MT-CO2
  "ENST00000361851", # MT-ATP8
  "ENST00000361899", # MT-ATP6
  "ENST00000362079", # MT-CO3
  "ENST00000361227", # MT-ND3
  "ENST00000361335", # MT-ND4L
  "ENST00000361381", # MT-ND4
  "ENST00000361567", # MT-ND5
  "ENST00000361681", # MT-ND6
  "ENST00000361789"  # MT-CYB
)

# Known CPTAC RNA-seq library preparation protocols across the 10 cohorts
COHORT_LIBRARY_PROTOCOL <- c(
  BRCA  = "CPTAC-2 (Poly-A)",
  CCRCC = "CPTAC-3 (Ribo-Zero Total RNA)",
  COAD  = "CPTAC-2 (Poly-A)",
  GBM   = "CPTAC-3 (Ribo-Zero Total RNA)",
  HNSCC = "CPTAC-3 (Ribo-Zero Total RNA)",
  LSCC  = "CPTAC-3 (Ribo-Zero Total RNA)",
  LUAD  = "CPTAC-3 (Ribo-Zero Total RNA)",
  OV    = "CPTAC-2 (Poly-A)",
  PDAC  = "CPTAC-3 (Ribo-Zero Total RNA)",
  UCEC  = "CPTAC-3 (Ribo-Zero Total RNA)"
)

# ---- 1a. Annotation and Visualization Settings -------------------------------

# GENCODE v34 basic GTF download and local TSV cache
DOWNLOAD_GENCODE_V34_GTF <- TRUE
LOCAL_GENCODE_V34_GTF    <- NULL   # optional local GENCODE v34 GTF
KEEP_DOWNLOADED_GTF      <- FALSE  # retain downloaded .gtf.gz
GENCODE_V34_CACHE_TSV    <- file.path(DIR_CACHE, "gencode_v34_basic_transcript_annotation.tsv")
GENCODE_V34_URLS         <- c(
  "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_34/gencode.v34.basic.annotation.gtf.gz",
  "ftp://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_34/gencode.v34.basic.annotation.gtf.gz"
)

# Cross-validation & table export toggles
VALIDATE_AGAINST_RSEM_GENE <- TRUE
EXPORT_PER_SAMPLE_TPM      <- TRUE

# Heatmap gradient palette (butter-yellow to emerald-green)
TPM_PALETTE    <- c("#FFF7BC", "#E2F0A3", "#B4DF86", "#72C172", "#2BA260")
TILE_BORDER    <- "white"
TILE_LINEWIDTH <- 0.70
TEXT_SIZE_CELL <- 3.25
HEATMAP_WIDTH  <- 8.8
HEATMAP_HEIGHT <- 5.0
OUT_DPI        <- 600L
PNG_DPI        <- 300L

# Validate required CPTAC isoform FPKM input files upfront
isoform_paths <- stats::setNames(
  file.path(
    BASE_DIR, DATASETS,
    paste0(DATASETS, "_RNAseq_isoform_FPKM_log2_Tumor.txt")
  ),
  DATASETS
)
rsem_paths <- stats::setNames(
  file.path(
    BASE_DIR, DATASETS,
    paste0(DATASETS, "_RNAseq_gene_RSEM_coding_UQ_1500_log2_Tumor.txt")
  ),
  DATASETS
)

missing_isoform <- isoform_paths[!file.exists(isoform_paths)]
if (length(missing_isoform) > 0L) {
  stop(
    "Missing required CPTAC isoform FPKM file(s):\n  ",
    paste(missing_isoform, collapse = "\n  "),
    call. = FALSE
  )
}

message("============================================================")
message("  CSN Subunits mRNA TPM Cross-Dataset Heatmap (CPTAC)")
message("  Project root     : ", BASE_DIR)
message("  Output directory : ", OUT_ROOT)
message("  Datasets (x-axis): ", paste(DATASETS, collapse = ", "))
message("  Subunits (y-axis): ", paste(CSN_SUBUNITS, collapse = ", "))
message("============================================================\n")

# ==============================================================================
# Section 2: Helper Functions (GTF Parsing, Graphics Devices, Styled Excel)
# ==============================================================================

#' Strip version suffix from Ensembl IDs while preserving _PAR_Y distinction
strip_ensembl_version <- function(x) {
  sub("\\.[0-9]+(_PAR_Y)?$", "\\1", as.character(x))
}

#' Extract a named attribute value from GTF column 9 with strict key boundaries
extract_gtf_attr <- function(attr_vec, key) {
  key_pat <- paste0('(?:^|;\\s*)', key, ' "')
  has_key <- grepl(key_pat, attr_vec, perl = TRUE)
  out     <- rep(NA_character_, length(attr_vec))
  if (any(has_key)) {
    val_pat <- paste0('^(?:.*;\\s*)?', key, ' "([^"]+)".*$')
    out[has_key] <- sub(val_pat, "\\1", attr_vec[has_key], perl = TRUE)
  }
  out
}

#' Stream-parse transcript annotations from GENCODE GTF/GTF.GZ
parse_gencode_gtf_transcripts <- function(gtf_path, chunk_size = 100000L) {
  if (!file.exists(gtf_path)) {
    stop("GTF file not found: ", gtf_path, call. = FALSE)
  }
  message("[Annotation] Parsing transcript records from: ", basename(gtf_path))

  is_gz <- grepl("\\.gz$", gtf_path, ignore.case = TRUE)
  con   <- if (is_gz) gzfile(gtf_path, open = "rt") else file(gtf_path, open = "rt")
  on.exit(close(con), add = TRUE)

  tx_chunks <- list()
  n_lines_read <- 0L

  repeat {
    lines <- readLines(con, n = chunk_size, warn = FALSE)
    if (length(lines) == 0L) break
    n_lines_read <- n_lines_read + length(lines)

    # Prefilter transcript feature lines
    keep <- !startsWith(lines, "#") & grepl("\ttranscript\t", lines, fixed = TRUE)
    if (any(keep)) {
      tx_chunks[[length(tx_chunks) + 1L]] <- lines[keep]
    }
  }

  if (length(tx_chunks) == 0L) {
    stop("No 'transcript' feature rows found in GTF: ", gtf_path, call. = FALSE)
  }

  tx_lines <- unlist(tx_chunks, use.names = FALSE)
  rm(tx_chunks)

  fields <- data.table::tstrsplit(tx_lines, "\t", fixed = TRUE, keep = c(1L, 3L, 9L))
  rm(tx_lines)

  exact_tx <- !is.na(fields[[2L]]) & (fields[[2L]] == "transcript")
  seq_vec  <- fields[[1L]][exact_tx]
  attr_vec <- fields[[3L]][exact_tx]
  rm(fields)

  tx_dt <- data.table::data.table(
    seqnames        = seq_vec,
    transcript_id   = extract_gtf_attr(attr_vec, "transcript_id"),
    gene_id         = extract_gtf_attr(attr_vec, "gene_id"),
    gene_name       = extract_gtf_attr(attr_vec, "gene_name"),
    gene_type       = extract_gtf_attr(attr_vec, "gene_type"),
    transcript_type = extract_gtf_attr(attr_vec, "transcript_type")
  )
  tx_dt <- tx_dt[!is.na(transcript_id) & nzchar(transcript_id)]
  tx_dt[, `:=`(
    transcript_id_base = strip_ensembl_version(transcript_id),
    gene_id_base       = strip_ensembl_version(gene_id)
  )]
  tx_dt <- unique(tx_dt, by = "transcript_id")

  message(sprintf(
    "[Annotation] Scanned %s GTF lines -> extracted %s unique GENCODE transcripts (%s protein-coding, %s nuclear protein-coding)",
    format(n_lines_read, big.mark = ","),
    format(nrow(tx_dt), big.mark = ","),
    format(sum(tx_dt$gene_type == "protein_coding", na.rm = TRUE), big.mark = ","),
    format(sum(tx_dt$gene_type == "protein_coding" & tx_dt$seqnames != "chrM", na.rm = TRUE), big.mark = ",")
  ))
  tx_dt
}

#' Acquire or load cached GENCODE v34 basic transcript annotation table
resolve_gencode_v34_annotation <- function(cache_tsv    = GENCODE_V34_CACHE_TSV,
                                           local_gtf    = LOCAL_GENCODE_V34_GTF,
                                           allow_dl     = DOWNLOAD_GENCODE_V34_GTF,
                                           keep_gtf     = KEEP_DOWNLOADED_GTF,
                                           urls         = GENCODE_V34_URLS,
                                           cache_dir    = DIR_CACHE) {
  req_cols <- c(
    "seqnames", "transcript_id", "gene_id", "gene_name",
    "gene_type", "transcript_type", "transcript_id_base", "gene_id_base"
  )

  # 1. Reuse existing cached TSV if intact
  if (file.exists(cache_tsv)) {
    cached <- tryCatch(
      data.table::fread(cache_tsv, sep = "\t", header = TRUE, na.strings = c("NA", "")),
      error = function(e) NULL
    )
    if (!is.null(cached) && all(req_cols %in% names(cached)) && nrow(cached) >= 100000L) {
      message(sprintf(
        "[Annotation] Loaded cached GENCODE v34 basic transcript table (%s transcripts): %s",
        format(nrow(cached), big.mark = ","), cache_tsv
      ))
      return(list(tx_dt = cached, source = paste0("cache:", cache_tsv)))
    }
  }

  # 2. Parse user-supplied local GTF if provided
  if (!is.null(local_gtf) && nzchar(local_gtf) && file.exists(local_gtf)) {
    tx_dt <- parse_gencode_gtf_transcripts(local_gtf)
    data.table::fwrite(tx_dt, cache_tsv, sep = "\t")
    message("[Annotation] Cached parsed transcript table to: ", cache_tsv)
    return(list(tx_dt = tx_dt, source = paste0("local_gtf:", local_gtf)))
  }

  # 3. Check if a downloaded GTF already exists inside cache_dir
  gtf_dest <- file.path(cache_dir, "gencode.v34.basic.annotation.gtf.gz")
  if (file.exists(gtf_dest) && file.info(gtf_dest)$size > 1e7) {
    tx_dt <- tryCatch(parse_gencode_gtf_transcripts(gtf_dest), error = function(e) NULL)
    if (!is.null(tx_dt) && nrow(tx_dt) >= 100000L) {
      data.table::fwrite(tx_dt, cache_tsv, sep = "\t")
      if (!keep_gtf) unlink(gtf_dest)
      return(list(tx_dt = tx_dt, source = paste0("local_cached_gtf:", gtf_dest)))
    }
  }

  # 4. Download official GENCODE v34 basic GTF from EMBL-EBI
  if (isTRUE(allow_dl)) {
    old_timeout <- getOption("timeout", default = 60)
    options(timeout = max(300, as.numeric(old_timeout)))
    on.exit(options(timeout = old_timeout), add = TRUE)

    dl_ok <- FALSE
    used_url <- NA_character_
    for (u in urls) {
      message("[Annotation] Downloading GENCODE v34 basic GTF (~26 MB) from:\n  ", u)
      ok_try <- tryCatch({
        if (HAS_CURL) {
          curl::curl_download(url = u, destfile = gtf_dest, quiet = FALSE)
        } else {
          status <- utils::download.file(url = u, destfile = gtf_dest, mode = "wb", quiet = FALSE)
          if (!identical(as.integer(status), 0L)) stop("Non-zero download status")
        }
        file.exists(gtf_dest) && file.info(gtf_dest)$size > 1e7
      }, error = function(e) {
        message("  [Warning] Download failed for ", u, ": ", conditionMessage(e))
        if (file.exists(gtf_dest)) unlink(gtf_dest)
        FALSE
      })
      if (isTRUE(ok_try)) {
        dl_ok <- TRUE
        used_url <- u
        break
      }
    }

    if (dl_ok) {
      tx_dt <- tryCatch(parse_gencode_gtf_transcripts(gtf_dest), error = function(e) {
        warning("[Annotation] Failed to parse downloaded GTF: ", conditionMessage(e))
        NULL
      })
      if (!is.null(tx_dt) && nrow(tx_dt) >= 100000L) {
        data.table::fwrite(tx_dt, cache_tsv, sep = "\t")
        message("[Annotation] Saved compact transcript annotation cache: ", cache_tsv)
        if (!keep_gtf) {
          unlink(gtf_dest)
          message("[Annotation] Removed temporary .gtf.gz (set KEEP_DOWNLOADED_GTF = TRUE to retain)")
        }
        return(list(tx_dt = tx_dt, source = paste0("downloaded:", used_url)))
      }
    }
  }

  # 5. Graceful offline fallback
  warning(
    "[Annotation] Full GENCODE v34 basic transcript annotation is unavailable ",
    "(offline or download disabled). Proceeding with built-in verified 42-transcript ",
    "CSN mapping for 03_all_transcript_TPM only.\n",
    "  To enable 01_nuclear_protein_coding_TPM and 02_protein_coding_TPM, either run ",
    "with internet access or place gencode.v34.basic.annotation.gtf.gz into:\n  ",
    cache_dir,
    call. = FALSE
  )
  list(tx_dt = NULL, source = "builtin_CSN_42tx_fallback")
}

#' Open a portable high-resolution TIFF device across macOS, Linux, and Windows
open_tiff_device <- function(filename, width, height, dpi = OUT_DPI) {
  if (HAS_RAGG) {
    ragg::agg_tiff(
      filename    = filename,
      width       = width,
      height      = height,
      units       = "in",
      res         = dpi,
      compression = "lzw",
      background  = "white"
    )
  } else if (identical(Sys.info()[["sysname"]], "Darwin")) {
    # Fall back to uncompressed TIFF on macOS Quartz
    grDevices::tiff(
      filename = filename,
      width    = width,
      height   = height,
      units    = "in",
      res      = dpi,
      bg       = "white"
    )
  } else {
    grDevices::tiff(
      filename    = filename,
      width       = width,
      height      = height,
      units       = "in",
      res         = dpi,
      compression = "lzw",
      bg          = "white"
    )
  }
}

#' Save ggplot as 600 DPI TIFF, vector PDF, and 300 DPI PNG
save_plot_bundle <- function(plot_obj,
                             out_base,
                             width   = HEATMAP_WIDTH,
                             height  = HEATMAP_HEIGHT,
                             dpi     = OUT_DPI,
                             png_dpi = PNG_DPI) {
  tiff_file <- paste0(out_base, ".tiff")
  pdf_file  <- paste0(out_base, ".pdf")
  png_file  <- paste0(out_base, ".png")

  open_tiff_device(filename = tiff_file, width = width, height = height, dpi = dpi)
  tryCatch(print(plot_obj), finally = grDevices::dev.off())

  ggplot2::ggsave(
    filename  = pdf_file,
    plot      = plot_obj,
    width     = width,
    height    = height,
    units     = "in",
    bg        = "white",
    limitsize = FALSE
  )

  if (HAS_RAGG) {
    ragg::agg_png(
      filename   = png_file,
      width      = width,
      height     = height,
      units      = "in",
      res        = png_dpi,
      background = "white"
    )
    tryCatch(print(plot_obj), finally = grDevices::dev.off())
  } else {
    ggplot2::ggsave(
      filename  = png_file,
      plot      = plot_obj,
      width     = width,
      height    = height,
      units     = "in",
      dpi       = png_dpi,
      bg        = "white",
      limitsize = FALSE
    )
  }

  message(sprintf("  Saved: %s (.tiff, .pdf, .png)", basename(out_base)))
  invisible(list(tiff = tiff_file, pdf = pdf_file, png = png_file))
}

#' Write styled multi-sheet Excel workbook
write_styled_xlsx <- function(sheets_list, out_path) {
  header_style <- openxlsx::createStyle(
    textDecoration = "bold",
    halign         = "center",
    border         = "bottom",
    fgFill         = "#4472C4",
    fontColour     = "white"
  )
  wb <- openxlsx::createWorkbook()
  for (sheet_name in names(sheets_list)) {
    df_sheet <- as.data.frame(sheets_list[[sheet_name]], check.names = FALSE)
    if (is.null(df_sheet) || nrow(df_sheet) == 0L) next
    safe_sheet <- substr(gsub("[\\[\\]\\*\\?/\\\\:]", "_", sheet_name), 1L, 31L)
    openxlsx::addWorksheet(wb, safe_sheet)
    openxlsx::writeData(wb, safe_sheet, df_sheet, withFilter = TRUE)
    openxlsx::addStyle(
      wb, safe_sheet, header_style,
      rows = 1L, cols = seq_len(ncol(df_sheet)), gridExpand = TRUE
    )
    openxlsx::setColWidths(
      wb, safe_sheet,
      cols = seq_len(ncol(df_sheet)), widths = "auto"
    )
  }
  openxlsx::saveWorkbook(wb, out_path, overwrite = TRUE)
}

#' Compute safe Pearson and Spearman correlations on complete finite pairs
compute_pair_concordance <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  n  <- sum(ok)
  if (n < 3L) {
    return(list(n = as.integer(n), pearson_r = NA_real_, spearman_rho = NA_real_))
  }
  xv <- as.numeric(x[ok])
  yv <- as.numeric(y[ok])
  if (stats::sd(xv) == 0 || stats::sd(yv) == 0) {
    return(list(n = as.integer(n), pearson_r = NA_real_, spearman_rho = NA_real_))
  }
  list(
    n            = as.integer(n),
    pearson_r    = suppressWarnings(stats::cor(xv, yv, method = "pearson")),
    spearman_rho = suppressWarnings(stats::cor(xv, yv, method = "spearman"))
  )
}

# ==============================================================================
# Section 3: Resolve GENCODE v34 Basic Annotation & Verify CSN Mapping
# ==============================================================================

annot_res <- resolve_gencode_v34_annotation()
gencode_tx_dt <- annot_res$tx_dt
HAS_FULL_BIOTYPE <- !is.null(gencode_tx_dt)

# Build CSN transcript-to-subunit mapping table
csn_tx_map <- data.table::copy(VERIFIED_GENCODE_V34_CSN_TX)
csn_tx_map[, mapping_source := "verified_GENCODE_v34_basic"]

if (HAS_FULL_BIOTYPE) {
  gtf_csn <- gencode_tx_dt[gene_id_base %in% unname(CANONICAL_CSN_ENSEMBL)]
  ens2sub <- stats::setNames(names(CANONICAL_CSN_ENSEMBL), unname(CANONICAL_CSN_ENSEMBL))
  gtf_csn[, subunit := unname(ens2sub[gene_id_base])]

  # Cross-check exact transcript set agreement between GTF and built-in table
  only_in_gtf     <- setdiff(gtf_csn$transcript_id_base, csn_tx_map$transcript_id_base)
  only_in_builtin <- setdiff(csn_tx_map$transcript_id_base, gtf_csn$transcript_id_base)

  if (length(only_in_gtf) == 0L && length(only_in_builtin) == 0L) {
    message(sprintf(
      "[Mapping] 100%% exact match between GENCODE v34 GTF and verified CSN table (%d transcripts across 10 subunits)",
      nrow(gtf_csn)
    ))
  } else {
    warning(sprintf(
      "[Mapping] GENCODE v34 GTF differs from built-in table (only_in_gtf=%d, only_in_builtin=%d); using GTF records.",
      length(only_in_gtf), length(only_in_builtin)
    ))
  }

  # Use full GTF metadata (seqnames, gene_type, transcript_type) for CSN mapping
  csn_tx_map <- gtf_csn[, .(
    subunit            = subunit,
    gene_id_base       = gene_id_base,
    gene_id_v34        = gene_id,
    gene_name_gtf      = gene_name,
    seqnames           = seqnames,
    transcript_id_v34  = transcript_id,
    transcript_id_base = transcript_id_base,
    gene_type          = gene_type,
    transcript_type    = transcript_type,
    mapping_source     = "GENCODE_v34_basic_GTF"
  )]
  csn_tx_map[, subunit_ord := match(subunit, CSN_SUBUNITS)]
  data.table::setorder(csn_tx_map, subunit_ord, transcript_id_base)
  csn_tx_map[, subunit_ord := NULL]
} else {
  csn_tx_map[, `:=`(
    gene_id_v34     = NA_character_,
    gene_name_gtf   = subunit,
    seqnames        = NA_character_,
    gene_type       = "protein_coding",
    transcript_type = NA_character_
  )]
}

# Active TPM normalization modes
ACTIVE_TPM_MODES <- if (HAS_FULL_BIOTYPE) {
  c("nuclear_protein_coding_TPM", "protein_coding_TPM", "all_transcript_TPM")
} else {
  c("all_transcript_TPM")
}

MODE_OUT_DIRS <- c(
  nuclear_protein_coding_TPM = DIR_NUC,
  protein_coding_TPM         = DIR_PC,
  all_transcript_TPM         = DIR_ALL
)

MODE_LABELS <- c(
  nuclear_protein_coding_TPM = "Nuclear protein-coding TPM (GENCODE v34 basic, excluding chrM)",
  protein_coding_TPM         = "Protein-coding TPM (GENCODE v34 basic pTPM, including chrM)",
  all_transcript_TPM         = "All-transcript TPM (unfiltered 108,777 GENCODE v34 basic transcripts)"
)

# ==============================================================================
# Section 4: Compute Per-Sample & Cohort-Level CSN TPM Across All 10 Cohorts
# ==============================================================================

summary_rows_list    <- list()
qc_rows_list         <- list()
validation_rows_list <- list()
isoform_rows_list    <- list()
mapping_audit_list   <- list()

# Pre-index GENCODE biotype lookup tables if full GTF annotation is loaded
if (HAS_FULL_BIOTYPE) {
  gtf_by_exact <- gencode_tx_dt[, .(transcript_id, seqnames, gene_type, transcript_type)]
  gtf_by_base  <- unique(gencode_tx_dt[, .(transcript_id_base, seqnames, gene_type, transcript_type)],
                         by = "transcript_id_base")
}

for (ds in DATASETS) {
  message(sprintf("\n========== Processing cohort: %s ==========", ds))
  iso_file <- isoform_paths[[ds]]

  iso_dt <- data.table::fread(
    iso_file,
    header      = TRUE,
    check.names = FALSE,
    na.strings  = c("NA", "NaN", "nan", "")
  )
  idx_col    <- names(iso_dt)[1L]
  sample_ids <- setdiff(names(iso_dt), idx_col)
  n_samples  <- length(sample_ids)
  tx_ids_raw <- as.character(iso_dt[[idx_col]])
  tx_ids_base <- strip_ensembl_version(tx_ids_raw)

  message(sprintf(
    "[%s] Loaded isoform FPKM matrix: %s transcripts x %d tumors (%s)",
    ds, format(length(tx_ids_raw), big.mark = ","), n_samples,
    unname(COHORT_LIBRARY_PROTOCOL[ds])
  ))

  # Convert to double matrix and verify log2(FPKM + 1) scale
  log2_mat <- as.matrix(iso_dt[, ..sample_ids])
  rm(iso_dt)
  storage.mode(log2_mat) <- "double"
  log2_mat[!is.finite(log2_mat)] <- NA_real_

  min_val <- min(log2_mat, na.rm = TRUE)
  max_val <- max(log2_mat, na.rm = TRUE)
  n_na_total <- sum(is.na(log2_mat))
  if (min_val < -1e-6) {
    warning(sprintf(
      "[%s] Unexpected negative value(s) detected in isoform log2 matrix (min = %.4f); clamping inverted FPKM at 0.",
      ds, min_val
    ))
  }

  # Invert log2(FPKM + 1) -> linear FPKM = max(2^x - 1, 0); NAs remain NA
  fpkm_mat <- (2^log2_mat) - 1
  rm(log2_mat)
  fpkm_mat[is.finite(fpkm_mat) & fpkm_mat < 0] <- 0

  # ---- 4a. Compute per-sample transcriptome FPKM denominators ----------------
  denom_list <- list()
  denom_all  <- colSums(fpkm_mat, na.rm = TRUE)
  denom_all[colSums(is.finite(fpkm_mat)) == 0L | denom_all <= 0] <- NA_real_
  denom_list[["all_transcript_TPM"]] <- denom_all

  if (HAS_FULL_BIOTYPE) {
    # Exact versioned match first; base-ID fallback only for unmatched entries
    m_exact <- match(tx_ids_raw, gtf_by_exact$transcript_id)
    tx_gene_type <- gtf_by_exact$gene_type[m_exact]
    tx_seqnames  <- gtf_by_exact$seqnames[m_exact]

    unmatched <- which(is.na(m_exact))
    if (length(unmatched) > 0L) {
      m_base <- match(tx_ids_base[unmatched], gtf_by_base$transcript_id_base)
      tx_gene_type[unmatched] <- gtf_by_base$gene_type[m_base]
      tx_seqnames[unmatched]  <- gtf_by_base$seqnames[m_base]
    }

    n_annotated <- sum(!is.na(tx_gene_type))
    is_pc       <- !is.na(tx_gene_type) & (tx_gene_type == "protein_coding")
    is_mt       <- !is.na(tx_seqnames)  & (tx_seqnames == "chrM")
    is_nuc_pc   <- is_pc & !is_mt
    is_mt_pc    <- is_pc & is_mt
    is_non_pc   <- !is_pc

    denom_pc     <- colSums(fpkm_mat[is_pc,     , drop = FALSE], na.rm = TRUE)
    denom_nuc_pc <- colSums(fpkm_mat[is_nuc_pc, , drop = FALSE], na.rm = TRUE)
    denom_mt_pc  <- colSums(fpkm_mat[is_mt_pc,  , drop = FALSE], na.rm = TRUE)
    denom_non_pc <- colSums(fpkm_mat[is_non_pc, , drop = FALSE], na.rm = TRUE)

    denom_pc[denom_pc <= 0]         <- NA_real_
    denom_nuc_pc[denom_nuc_pc <= 0] <- NA_real_

    denom_list[["protein_coding_TPM"]]         <- denom_pc
    denom_list[["nuclear_protein_coding_TPM"]] <- denom_nuc_pc

    pct_nuc_pc <- 100 * denom_nuc_pc / denom_all
    pct_mt_pc  <- 100 * denom_mt_pc  / denom_all
    pct_non_pc <- 100 * denom_non_pc / denom_all

    message(sprintf(
      "[%s] Annotated %s / %s transcripts (%.2f%%) | Median total FPKM = %s (Nuclear PC: %.1f%%, MT PC: %.1f%%, Non-coding: %.1f%%)",
      ds,
      format(n_annotated, big.mark = ","),
      format(length(tx_ids_raw), big.mark = ","),
      100 * n_annotated / length(tx_ids_raw),
      format(round(stats::median(denom_all, na.rm = TRUE)), big.mark = ","),
      stats::median(pct_nuc_pc, na.rm = TRUE),
      stats::median(pct_mt_pc,  na.rm = TRUE),
      stats::median(pct_non_pc, na.rm = TRUE)
    ))

    qc_rows_list[[ds]] <- data.table::data.table(
      dataset                        = ds,
      library_protocol               = unname(COHORT_LIBRARY_PROTOCOL[ds]),
      n_tumor_samples                = as.integer(n_samples),
      n_transcripts_total            = as.integer(length(tx_ids_raw)),
      n_transcripts_annotated        = as.integer(n_annotated),
      n_transcripts_protein_coding   = as.integer(sum(is_pc)),
      n_transcripts_nuclear_pc       = as.integer(sum(is_nuc_pc)),
      n_transcripts_mt_pc            = as.integer(sum(is_mt_pc)),
      log2_min                       = round(min_val, 4),
      log2_max                       = round(max_val, 4),
      n_missing_entries              = as.integer(n_na_total),
      median_total_FPKM_all          = round(stats::median(denom_all,    na.rm = TRUE), 2),
      median_total_FPKM_pc           = round(stats::median(denom_pc,     na.rm = TRUE), 2),
      median_total_FPKM_nuclear_pc   = round(stats::median(denom_nuc_pc, na.rm = TRUE), 2),
      median_total_FPKM_mt_pc        = round(stats::median(denom_mt_pc,  na.rm = TRUE), 2),
      median_total_FPKM_noncoding    = round(stats::median(denom_non_pc, na.rm = TRUE), 2),
      median_pct_nuclear_pc          = round(stats::median(pct_nuc_pc,   na.rm = TRUE), 2),
      median_pct_mt_pc               = round(stats::median(pct_mt_pc,    na.rm = TRUE), 2),
      median_pct_noncoding           = round(stats::median(pct_non_pc,   na.rm = TRUE), 2)
    )
  } else {
    is_mt_fallback <- tx_ids_base %in% CANONICAL_MT_CODING_TX
    denom_mt_pc    <- colSums(fpkm_mat[is_mt_fallback, , drop = FALSE], na.rm = TRUE)
    pct_mt_pc      <- 100 * denom_mt_pc / denom_all

    qc_rows_list[[ds]] <- data.table::data.table(
      dataset                        = ds,
      library_protocol               = unname(COHORT_LIBRARY_PROTOCOL[ds]),
      n_tumor_samples                = as.integer(n_samples),
      n_transcripts_total            = as.integer(length(tx_ids_raw)),
      n_transcripts_annotated        = NA_integer_,
      n_transcripts_protein_coding   = NA_integer_,
      n_transcripts_nuclear_pc       = NA_integer_,
      n_transcripts_mt_pc            = as.integer(sum(is_mt_fallback)),
      log2_min                       = round(min_val, 4),
      log2_max                       = round(max_val, 4),
      n_missing_entries              = as.integer(n_na_total),
      median_total_FPKM_all          = round(stats::median(denom_all,   na.rm = TRUE), 2),
      median_total_FPKM_pc           = NA_real_,
      median_total_FPKM_nuclear_pc   = NA_real_,
      median_total_FPKM_mt_pc        = round(stats::median(denom_mt_pc, na.rm = TRUE), 2),
      median_total_FPKM_noncoding    = NA_real_,
      median_pct_nuclear_pc          = NA_real_,
      median_pct_mt_pc               = round(stats::median(pct_mt_pc,   na.rm = TRUE), 2),
      median_pct_noncoding           = NA_real_
    )
  }

  # ---- 4b. Map and aggregate CSN subunit isoforms to gene-level FPKM ---------
  gene_fpkm_mat <- matrix(
    NA_real_,
    nrow     = length(CSN_SUBUNITS),
    ncol     = n_samples,
    dimnames = list(CSN_SUBUNITS, sample_ids)
  )
  n_iso_per_sub <- stats::setNames(integer(length(CSN_SUBUNITS)), CSN_SUBUNITS)

  for (sub in CSN_SUBUNITS) {
    sub_tx_tbl <- csn_tx_map[subunit == sub]
    # Exact versioned match first; base-ID fallback if transcript version differs
    row_hits <- match(sub_tx_tbl$transcript_id_v34, tx_ids_raw)
    miss_tx  <- which(is.na(row_hits))
    if (length(miss_tx) > 0L) {
      row_hits[miss_tx] <- match(sub_tx_tbl$transcript_id_base[miss_tx], tx_ids_base)
    }

    valid_mask <- !is.na(row_hits)
    matched_idx <- unique(row_hits[valid_mask])
    n_iso_per_sub[[sub]] <- length(matched_idx)

    # Record transcript mapping summary on first dataset
    if (ds == DATASETS[1L]) {
      mapping_audit_list[[sub]] <- data.table::data.table(
        subunit            = sub,
        gene_id_base       = sub_tx_tbl$gene_id_base,
        transcript_id_ref  = sub_tx_tbl$transcript_id_v34,
        transcript_id_base = sub_tx_tbl$transcript_id_base,
        transcript_in_data = ifelse(valid_mask, tx_ids_raw[row_hits], NA_character_),
        matched_in_matrix  = valid_mask,
        gene_type          = sub_tx_tbl$gene_type,
        transcript_type    = sub_tx_tbl$transcript_type,
        mapping_source     = sub_tx_tbl$mapping_source
      )
    }

    if (length(matched_idx) == 0L) {
      warning(sprintf("[%s] No transcripts matched for CSN subunit %s!", ds, sub))
      next
    }

    sub_fpkm <- fpkm_mat[matched_idx, , drop = FALSE]
    all_na_sam <- colSums(is.finite(sub_fpkm)) == 0L
    g_sum <- colSums(sub_fpkm, na.rm = TRUE)
    g_sum[all_na_sam] <- NA_real_
    gene_fpkm_mat[sub, ] <- g_sum

    # Record per-isoform median FPKM and primary-mode median TPM breakdown
    primary_mode  <- ACTIVE_TPM_MODES[1L]
    primary_denom <- denom_list[[primary_mode]]
    for (k in seq_len(nrow(sub_fpkm))) {
      iso_fpkm_vec <- sub_fpkm[k, ]
      iso_tpm_vec  <- (iso_fpkm_vec / primary_denom) * 1e6
      iso_share    <- ifelse(g_sum > 0, 100 * iso_fpkm_vec / g_sum, NA_real_)
      isoform_rows_list[[length(isoform_rows_list) + 1L]] <- data.table::data.table(
        dataset                  = ds,
        subunit                  = sub,
        transcript_id            = tx_ids_raw[matched_idx[k]],
        primary_tpm_mode         = primary_mode,
        n_samples                = as.integer(sum(is.finite(iso_fpkm_vec))),
        median_isoform_FPKM      = round(stats::median(iso_fpkm_vec, na.rm = TRUE), 4),
        mean_isoform_FPKM        = round(mean(iso_fpkm_vec, na.rm = TRUE), 4),
        median_isoform_TPM       = round(stats::median(iso_tpm_vec, na.rm = TRUE), 4),
        mean_isoform_TPM         = round(mean(iso_tpm_vec, na.rm = TRUE), 4),
        median_pct_of_gene_FPKM  = round(stats::median(iso_share, na.rm = TRUE), 2)
      )
    }
  }

  # Release full FPKM matrix
  rm(fpkm_mat)
  gc(verbose = FALSE)

  # ---- 4c. Optional RSEM gene-level matrix load for QC cross-validation ------
  rsem_csn_mat <- NULL
  rsem_file    <- rsem_paths[[ds]]
  if (isTRUE(VALIDATE_AGAINST_RSEM_GENE) && file.exists(rsem_file)) {
    rsem_dt <- data.table::fread(
      rsem_file,
      header      = TRUE,
      check.names = FALSE,
      na.strings  = c("NA", "NaN", "nan", "")
    )
    r_idx_col  <- names(rsem_dt)[1L]
    r_sams     <- setdiff(names(rsem_dt), r_idx_col)
    r_ens_base <- strip_ensembl_version(rsem_dt[[r_idx_col]])
    r_hits     <- match(unname(CANONICAL_CSN_ENSEMBL[CSN_SUBUNITS]), r_ens_base)
    valid_r    <- !is.na(r_hits)
    rsem_csn_mat <- matrix(
      NA_real_,
      nrow     = length(CSN_SUBUNITS),
      ncol     = length(r_sams),
      dimnames = list(CSN_SUBUNITS, r_sams)
    )
    if (any(valid_r)) {
      sub_r <- as.matrix(rsem_dt[r_hits[valid_r], ..r_sams])
      storage.mode(sub_r) <- "double"
      sub_r[!is.finite(sub_r)] <- NA_real_
      rsem_csn_mat[CSN_SUBUNITS[valid_r], ] <- sub_r
    }
    rm(rsem_dt)
  }

  # ---- 4d. Convert gene FPKM -> TPM for each normalization scope -------------
  for (mode_name in ACTIVE_TPM_MODES) {
    denom_vec <- denom_list[[mode_name]]
    gene_tpm_mat <- sweep(gene_fpkm_mat, MARGIN = 2L, STATS = denom_vec, FUN = "/") * 1e6
    gene_tpm_mat[!is.finite(gene_tpm_mat)] <- NA_real_

    # Export per-sample gene-level CSN TPM matrix if enabled
    if (isTRUE(EXPORT_PER_SAMPLE_TPM)) {
      sam_out_dt <- data.table::data.table(
        subunit = CSN_SUBUNITS,
        gene_id = unname(CANONICAL_CSN_ENSEMBL[CSN_SUBUNITS])
      )
      sam_out_dt <- cbind(sam_out_dt, data.table::as.data.table(round(gene_tpm_mat, 6)))
      data.table::fwrite(
        sam_out_dt,
        file.path(DIR_SAM, sprintf("%s_CSN_subunits_%s.csv", ds, mode_name))
      )
    }

    # Summarize across samples for each CSN subunit
    for (sub in CSN_SUBUNITS) {
      v_tpm  <- as.numeric(gene_tpm_mat[sub, ])
      v_fpkm <- as.numeric(gene_fpkm_mat[sub, ])
      fin    <- v_tpm[is.finite(v_tpm)]
      n_fin  <- length(fin)

      if (n_fin > 0L) {
        qs <- stats::quantile(fin, probs = c(0.25, 0.50, 0.75), names = FALSE)
        med_tpm <- qs[2L]
        q25_tpm <- qs[1L]
        q75_tpm <- qs[3L]
        iqr_tpm <- q75_tpm - q25_tpm
        mn_tpm  <- mean(fin)
        sd_tpm  <- if (n_fin >= 2L) stats::sd(fin) else NA_real_
        min_tpm <- min(fin)
        max_tpm <- max(fin)
        med_l2  <- stats::median(log2(fin + 1))
        mn_l2   <- mean(log2(fin + 1))
      } else {
        med_tpm <- q25_tpm <- q75_tpm <- iqr_tpm <- mn_tpm <- sd_tpm <- NA_real_
        min_tpm <- max_tpm <- med_l2 <- mn_l2 <- NA_real_
      }

      fin_fpkm <- v_fpkm[is.finite(v_fpkm)]
      med_fpkm <- if (length(fin_fpkm) > 0L) stats::median(fin_fpkm) else NA_real_
      mn_fpkm  <- if (length(fin_fpkm) > 0L) mean(fin_fpkm) else NA_real_

      summary_rows_list[[length(summary_rows_list) + 1L]] <- data.table::data.table(
        tpm_mode         = mode_name,
        dataset          = ds,
        library_protocol = unname(COHORT_LIBRARY_PROTOCOL[ds]),
        subunit          = sub,
        gene_id_base     = unname(CANONICAL_CSN_ENSEMBL[sub]),
        n_isoforms       = as.integer(n_iso_per_sub[[sub]]),
        n_samples        = as.integer(n_fin),
        median_TPM       = med_tpm,
        mean_TPM         = mn_tpm,
        sd_TPM           = sd_tpm,
        q25_TPM          = q25_tpm,
        q75_TPM          = q75_tpm,
        iqr_TPM          = iqr_tpm,
        min_TPM          = min_tpm,
        max_TPM          = max_tpm,
        median_log2_TPM1 = med_l2,
        mean_log2_TPM1   = mn_l2,
        median_raw_FPKM  = med_fpkm,
        mean_raw_FPKM    = mn_fpkm
      )

      # Cross-validate log2(TPM + 1) vs RSEM_coding_UQ_1500_log2
      if (!is.null(rsem_csn_mat)) {
        common_sams <- intersect(sample_ids, colnames(rsem_csn_mat))
        if (length(common_sams) >= 3L) {
          c_tpm <- compute_pair_concordance(
            log2(gene_tpm_mat[sub, common_sams] + 1),
            rsem_csn_mat[sub, common_sams]
          )
          c_fpkm <- compute_pair_concordance(
            log2(gene_fpkm_mat[sub, common_sams] + 1),
            rsem_csn_mat[sub, common_sams]
          )
          validation_rows_list[[length(validation_rows_list) + 1L]] <- data.table::data.table(
            tpm_mode                 = mode_name,
            dataset                  = ds,
            library_protocol         = unname(COHORT_LIBRARY_PROTOCOL[ds]),
            subunit                  = sub,
            n_matched_samples        = c_tpm$n,
            pearson_r_TPM_vs_RSEM    = round(c_tpm$pearson_r, 4),
            spearman_rho_TPM_vs_RSEM = round(c_tpm$spearman_rho, 4),
            pearson_r_FPKM_vs_RSEM   = round(c_fpkm$pearson_r, 4),
            spearman_rho_FPKM_vs_RSEM = round(c_fpkm$spearman_rho, 4)
          )
        }
      }
    }
  }
}

summary_dt    <- data.table::rbindlist(summary_rows_list,    use.names = TRUE, fill = TRUE)
qc_dt         <- data.table::rbindlist(qc_rows_list,         use.names = TRUE, fill = TRUE)
validation_dt <- if (length(validation_rows_list) > 0L) {
  data.table::rbindlist(validation_rows_list, use.names = TRUE, fill = TRUE)
} else {
  data.table::data.table()
}
isoform_dt    <- data.table::rbindlist(isoform_rows_list,    use.names = TRUE, fill = TRUE)
mapping_dt    <- data.table::rbindlist(mapping_audit_list,   use.names = TRUE, fill = TRUE)

# Lock deterministic row ordering across all summary tables
summary_dt[, `:=`(
  mode_ord = match(tpm_mode, ACTIVE_TPM_MODES),
  sub_ord  = match(subunit, CSN_SUBUNITS),
  ds_ord   = match(dataset, DATASETS)
)]
data.table::setorder(summary_dt, mode_ord, sub_ord, ds_ord)
summary_dt[, c("mode_ord", "sub_ord", "ds_ord") := NULL]

# ==============================================================================
# Section 5: Cross-Dataset TPM Heatmap Builder
# ==============================================================================

#' Build cross-dataset CSN subunit mRNA TPM heatmap
build_tpm_heatmap <- function(mode_dt,
                              value_col    = c("median_TPM", "mean_TPM"),
                              datasets     = DATASETS,
                              subunits     = CSN_SUBUNITS,
                              palette      = TPM_PALETTE,
                              legend_title = "TPM") {
  value_col <- match.arg(value_col)

  plot_df <- data.frame(
    dataset   = factor(mode_dt$dataset, levels = datasets),
    subunit   = factor(mode_dt$subunit, levels = rev(subunits)),
    tpm_val   = as.numeric(mode_dt[[value_col]]),
    stringsAsFactors = FALSE
  )
  plot_df$label_txt <- ifelse(
    is.finite(plot_df$tpm_val),
    sprintf("%.1f", plot_df$tpm_val),
    "NA"
  )

  # Build continuous colorbar guide compatible with ggplot2 >= 3.5 / 4.x
  cbar_guide <- ggplot2::guide_colorbar(
    theme = ggplot2::theme(
      legend.key.width  = grid::unit(0.45, "cm"),
      legend.key.height = grid::unit(3.60, "cm"),
      legend.ticks      = ggplot2::element_line(colour = "white", linewidth = 0.55),
      legend.frame      = ggplot2::element_blank()
    )
  )

  ggplot2::ggplot(plot_df, ggplot2::aes(x = dataset, y = subunit, fill = tpm_val)) +
    ggplot2::geom_tile(color = TILE_BORDER, linewidth = TILE_LINEWIDTH) +
    ggplot2::geom_text(
      ggplot2::aes(label = label_txt),
      color = "black",
      size  = TEXT_SIZE_CELL
    ) +
    ggplot2::scale_fill_gradientn(
      colours  = palette,
      breaks   = scales::breaks_pretty(n = 4),
      na.value = "grey90",
      name     = legend_title,
      guide    = cbar_guide
    ) +
    ggplot2::scale_x_discrete(expand = ggplot2::expansion(add = 0.65), drop = FALSE) +
    ggplot2::scale_y_discrete(expand = ggplot2::expansion(add = 0.65), drop = FALSE) +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_classic(base_size = 13) +
    ggplot2::theme(
      axis.line         = ggplot2::element_line(colour = "black", linewidth = 0.55),
      axis.ticks        = ggplot2::element_line(colour = "black", linewidth = 0.50),
      axis.ticks.length = grid::unit(0.14, "cm"),
      axis.text.x       = ggplot2::element_text(
        angle = 90, hjust = 1, vjust = 0.5, colour = "black", size = 11.5
      ),
      axis.text.y       = ggplot2::element_text(colour = "black", size = 11.5),
      axis.title        = ggplot2::element_blank(),
      legend.position   = "right",
      legend.title      = ggplot2::element_text(
        colour = "black", size = 11.5, margin = ggplot2::margin(b = 6)
      ),
      legend.text       = ggplot2::element_text(colour = "black", size = 10.5),
      plot.background   = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background  = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin       = ggplot2::margin(8, 12, 8, 8)
    )
}

#' Pivot summary statistic to wide heatmap matrix
build_wide_matrix_df <- function(mode_dt, value_col, datasets = DATASETS, subunits = CSN_SUBUNITS) {
  wide_dt <- data.table::dcast(
    mode_dt,
    subunit ~ dataset,
    value.var = value_col
  )
  wide_dt[, sub_ord := match(subunit, subunits)]
  data.table::setorder(wide_dt, sub_ord)
  wide_dt[, sub_ord := NULL]

  ordered_cols <- c("subunit", intersect(datasets, names(wide_dt)))
  wide_dt <- wide_dt[, ..ordered_cols]
  wide_dt
}

# ==============================================================================
# Section 6: Render Heatmaps & Export Tables / Master Excel Workbook
# ==============================================================================

message("\n============================================================")
message("  Generating Cross-Dataset CSN mRNA TPM Heatmaps & Tables")
message("============================================================\n")

excel_sheets <- list()

for (mode_name in ACTIVE_TPM_MODES) {
  mode_dt  <- summary_dt[tpm_mode == mode_name]
  mode_dir <- unname(MODE_OUT_DIRS[mode_name])
  mode_tag <- sub("_TPM$", "", mode_name)

  message(sprintf("[%s] %s", mode_name, unname(MODE_LABELS[mode_name])))

  for (stat_name in c("median", "mean")) {
    val_col <- paste0(stat_name, "_TPM")

    p_hm <- build_tpm_heatmap(
      mode_dt      = mode_dt,
      value_col    = val_col,
      datasets     = DATASETS,
      subunits     = CSN_SUBUNITS,
      palette      = TPM_PALETTE,
      legend_title = "TPM"
    )

    out_base <- file.path(
      mode_dir,
      sprintf("CPTAC_CSN_subunits_%s_%s_TPM_heatmap", mode_tag, stat_name)
    )
    save_plot_bundle(
      plot_obj = p_hm,
      out_base = out_base,
      width    = HEATMAP_WIDTH,
      height   = HEATMAP_HEIGHT,
      dpi      = OUT_DPI,
      png_dpi  = PNG_DPI
    )

    # Export wide Source Data matrix (exact heatmap row/column layout)
    wide_dt <- build_wide_matrix_df(mode_dt, value_col = val_col)
    wide_csv <- file.path(
      DIR_TBL,
      sprintf("CPTAC_CSN_subunits_%s_%s_TPM_wide.csv", mode_tag, stat_name)
    )
    data.table::fwrite(wide_dt, wide_csv)

    # Add rounded copy for clean Excel presentation
    wide_xlsx <- data.table::copy(wide_dt)
    num_cols <- setdiff(names(wide_xlsx), "subunit")
    for (nc in num_cols) {
      wide_xlsx[, (nc) := round(as.numeric(wide_xlsx[[nc]]), 2)]
    }
    sheet_key <- paste0(
      switch(
        mode_name,
        nuclear_protein_coding_TPM = "NucPC",
        protein_coding_TPM         = "ProtCod",
        all_transcript_TPM         = "AllTx",
        mode_tag
      ),
      "_", stat_name, "_TPM"
    )
    excel_sheets[[sheet_key]] <- wide_xlsx
  }
}

# Export master CSV tables
summary_csv    <- file.path(DIR_TBL, "CSN_subunits_CPTAC_TPM_summary_all_modes.csv")
qc_csv         <- file.path(DIR_TBL, "CPTAC_cohort_transcriptome_composition_QC.csv")
validation_csv <- file.path(DIR_TBL, "CSN_TPM_vs_RSEM_UQ1500_validation.csv")
isoform_csv    <- file.path(DIR_TBL, "CSN_isoform_level_FPKM_TPM_breakdown.csv")
mapping_csv    <- file.path(DIR_TBL, "CSN_GENCODE_v34_transcript_mapping_audit.csv")

data.table::fwrite(summary_dt,  summary_csv)
data.table::fwrite(qc_dt,       qc_csv)
data.table::fwrite(isoform_dt,  isoform_csv)
data.table::fwrite(mapping_dt,  mapping_csv)
if (nrow(validation_dt) > 0L) {
  data.table::fwrite(validation_dt, validation_csv)
}

# Assemble styled multi-sheet Excel master workbook
excel_sheets[["All_Modes_Long_Summary"]] <- summary_dt
excel_sheets[["Cohort_Composition_QC"]]  <- qc_dt
if (nrow(validation_dt) > 0L) {
  excel_sheets[["RSEM_CrossValidation"]] <- validation_dt
}
excel_sheets[["Isoform_Breakdown"]]      <- isoform_dt
excel_sheets[["CSN_Transcript_Map"]]     <- mapping_dt

master_xlsx <- file.path(DIR_TBL, "CSN_subunits_mRNA_TPM_master_summary.xlsx")
write_styled_xlsx(excel_sheets, master_xlsx)
message("\nSaved master Excel workbook: ", master_xlsx)

# Print quick console preview of the primary median TPM matrix
primary_mode_name <- ACTIVE_TPM_MODES[1L]
primary_wide <- build_wide_matrix_df(
  summary_dt[tpm_mode == primary_mode_name],
  value_col = "median_TPM"
)
message(sprintf("\n--- Primary Cohort Median TPM Preview (%s) ---", primary_mode_name))
preview_df <- as.data.frame(primary_wide)
for (cn in setdiff(names(preview_df), "subunit")) {
  preview_df[[cn]] <- round(preview_df[[cn]], 1)
}
print(preview_df, row.names = FALSE)

if (nrow(validation_dt) > 0L) {
  val_summary <- validation_dt[, .(
    median_pearson_r    = round(stats::median(pearson_r_TPM_vs_RSEM,    na.rm = TRUE), 3),
    min_pearson_r       = round(min(pearson_r_TPM_vs_RSEM,              na.rm = TRUE), 3),
    median_spearman_rho = round(stats::median(spearman_rho_TPM_vs_RSEM, na.rm = TRUE), 3)
  ), by = tpm_mode]
  message("\n--- Cross-Validation Summary vs RSEM_coding_UQ_1500_log2 ---")
  print(as.data.frame(val_summary), row.names = FALSE)
}

# ==============================================================================
# Section 7: Reproducibility Record (Session Info & Input MD5 Checksums)
# ==============================================================================

tracked_files <- stats::setNames(isoform_paths, paste0(names(isoform_paths), "_isoform_FPKM"))
if (file.exists(GENCODE_V34_CACHE_TSV)) {
  tracked_files <- c(tracked_files, gencode_v34_cache = GENCODE_V34_CACHE_TSV)
}

session_file <- file.path(OUT_ROOT, "sessionInfo.txt")
writeLines(
  c(
    paste("Run date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste("Project root:", BASE_DIR),
    paste("Output directory:", OUT_ROOT),
    paste("Annotation source:", annot_res$source),
    paste("Active TPM modes:", paste(ACTIVE_TPM_MODES, collapse = ", ")),
    paste("Datasets (x-axis order):", paste(DATASETS, collapse = ", ")),
    paste("Subunits (y-axis order):", paste(CSN_SUBUNITS, collapse = ", ")),
    paste("Palette:", paste(TPM_PALETTE, collapse = ", ")),
    sprintf("Heatmap dimensions: %.2f x %.2f in | TIFF DPI: %d | PNG DPI: %d",
            HEATMAP_WIDTH, HEATMAP_HEIGHT, OUT_DPI, PNG_DPI),
    "",
    "Input & annotation file MD5 checksums:",
    paste0("  ", names(tracked_files), ": ", unname(tools::md5sum(tracked_files))),
    "",
    utils::capture.output(utils::sessionInfo())
  ),
  session_file
)

message("\n============================================================")
message("  CSN Subunits mRNA TPM Cross-Dataset Heatmap completed!")
message("  Primary figure : ", file.path(
  unname(MODE_OUT_DIRS[primary_mode_name]),
  sprintf("CPTAC_CSN_subunits_%s_median_TPM_heatmap.tiff", sub("_TPM$", "", primary_mode_name))
))
message("  Master summary : ", master_xlsx)
message("  Session info   : ", session_file)
message("============================================================\n")
