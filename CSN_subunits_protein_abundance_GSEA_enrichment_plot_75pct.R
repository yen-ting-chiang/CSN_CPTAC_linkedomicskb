################################################################################
# CSN Subunits Protein Targeted GSEA Running-Score Plots (75% Completeness)
#
# Input : Per-cohort protein DEG outputs from CSN_subunits_protein_abundance_limma_DEG_75pct.R and MSigDB collections.
# Method: Compute exact weighted GSEA running enrichment curves and render single-pathway and multi-curve overlay figures.
# Output: 600 DPI TIFF, vector PDF, and targeted GSEA summary CSV files (75% sensitivity).
################################################################################

# ==============================================================================
# Section 0: Package Verification and Loading
# ==============================================================================

required_cran <- c("data.table", "msigdbr", "ggplot2", "scales", "cowplot")
required_bioc <- c("fgsea", "BiocParallel")

missing_cran <- required_cran[!vapply(required_cran, requireNamespace, logical(1), quietly = TRUE)]
missing_bioc <- required_bioc[!vapply(required_bioc, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_cran) > 0L || length(missing_bioc) > 0L) {
  msg <- "Missing required R package(s).\n"
  if (length(missing_cran) > 0L) {
    msg <- paste0(
      msg, "  Install CRAN packages: install.packages(c(",
      paste(sprintf('"%s"', missing_cran), collapse = ", "), "))\n"
    )
  }
  if (length(missing_bioc) > 0L) {
    msg <- paste0(
      msg, "  Install Bioconductor packages: BiocManager::install(c(",
      paste(sprintf('"%s"', missing_bioc), collapse = ", "), "))\n"
    )
  }
  stop(msg, call. = FALSE)
}

HAS_RAGG <- requireNamespace("ragg", quietly = TRUE)

suppressPackageStartupMessages({
  library(data.table)
  library(msigdbr)
  library(fgsea)
  library(BiocParallel)
  library(ggplot2)
  library(scales)
  library(cowplot)
})

# ==============================================================================
# Section 1: Portable Path Resolution and User Configuration
# ==============================================================================

#' Resolve project root directory portably across macOS, Windows, and Linux
resolve_base_path <- function() {
  is_project_root <- function(dir_path) {
    dir.exists(file.path(dir_path, "CSN_subunits_protein_abundance_limma_DEG_75pct")) ||
      file.exists(file.path(
        dir_path, "BRCA",
        "BRCA_proteomics_gene_abundance_log2_reference_intensity_normalized_Tumor.txt"
      )) ||
      file.exists(file.path(dir_path, "CSN_CPTAC_linkedomicskb.Rproj"))
  }

  if (is_project_root(getwd())) {
    return(normalizePath(getwd(), winslash = "/"))
  }

  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0L) {
    script_dir <- dirname(sub("^--file=", "", file_arg[1]))
    if (is_project_root(script_dir)) {
      return(normalizePath(script_dir, winslash = "/"))
    }
  }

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
    "Could not locate project root relative to current working directory (",
    getwd(), "). Please open CSN_CPTAC_linkedomicskb.Rproj or setwd() ",
    "to the project root before running this script.",
    call. = FALSE
  )
}

BASE_DIR <- resolve_base_path()
DEG_ROOT <- file.path(BASE_DIR, "CSN_subunits_protein_abundance_limma_DEG_75pct")
OUT_ROOT <- file.path(BASE_DIR, "CSN_subunits_protein_abundance_GSEA_enrichment_plot_75pct")
dir.create(OUT_ROOT, showWarnings = FALSE, recursive = TRUE)

# ---- 1a. Target strata, datasets, and predictors (NULL = all) ----------------
STRATA_TO_RUN     <- c("TP53_all")
DATASETS_TO_RUN   <- c("COAD")
PREDICTORS_TO_RUN <- c("COPS7A", "COPS7B")

# ---- 1b. Target MSigDB collections and gene sets -----------------------------
MSIGDB_TARGETS <- list(
  list(
    collection    = "H",
    subcollection = NULL,
    label         = "Hallmark",
    gene_sets     = c(
      "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"
    )
  )
)

# ---- 1c. GSEA parameters -----------------------------------------------------
GSEA_MIN_SIZE <- 15L    # minimum overlap size per gene set
GSEA_MAX_SIZE <- 500L   # maximum overlap size per gene set
GSEA_NPERM    <- 10000L # fgsea permutation count
GSEA_SEED     <- 42L    # RNG seed for deterministic reproducibility
GSEA_EPS      <- 0      # exact adaptive multilevel p-value boundary
GSEA_PARAM    <- 1      # weighting exponent p in weighted GSEA

# Evaluate full MSigDB collection for collection-wide BH FDR when TRUE
COMPUTE_COLLECTION_WIDE_FDR <- TRUE

# ---- 1d. Plot and export settings --------------------------------------------
EXPORT_INDIVIDUAL_WITH_STATS   <- TRUE # individual plot with stats
EXPORT_INDIVIDUAL_NO_STATS     <- TRUE # individual plot without stats
EXPORT_MULTI_PREDICTOR_OVERLAY <- TRUE # multi-predictor overlay plot
EXPORT_MULTI_GENESET_OVERLAY   <- TRUE # multi-geneset overlay plot
SAVE_FULL_COLLECTION_GSEA_CSV  <- TRUE # save full collection fgsea CSV

SINGLE_PLOT_WIDTH  <- 6.2   # inches (individual Broad GSEA-style plot)
SINGLE_PLOT_HEIGHT <- 6.0   # inches (individual Broad GSEA-style plot)
OVERLAY_PLOT_WIDTH <- 7.2   # overlay width (inches)
OUT_DPI            <- 600L  # publication-grade TIFF resolution (DPI)
RANK_GRADIENT_BINS <- 250L  # rank-metric gradient bins

# Classic Broad GSEA styling parameters (used for individual plots)
BROAD_CURVE_COLOR      <- "#18C418"  # classic GSEA green enrichment profile line
BROAD_POS_LABEL_COLOR  <- "#A51C1C"  # dark red positive-association label
BROAD_NEG_LABEL_COLOR  <- "#1A237E"  # dark blue negative-association label
BROAD_METRIC_FILL      <- "#B8B8B8"  # classic neutral grey ranked-metric fill
BROAD_GRADIENT_PALETTE <- c(         # symmetric blue-white-red rank color bar
  "#1A1AA8", "#5A5AE6", "#BFC0F6", "#FFFFFF", "#F6B4BA", "#E8656C", "#C41E25"
)

# Diverging palette for overlay plots
COL_POS_MAIN <- "#B2182B"   # positive NES (main/subgroup)
COL_NEG_MAIN <- "#2166AC"   # negative NES (main/subgroup)
COL_POS_INT  <- "#E06C00"   # positive NES for TP53_interaction
COL_NEG_INT  <- "#2E7D32"   # negative NES for TP53_interaction

# Optional custom named colors for overlay curves (NULL = auto)
OVERLAY_CUSTOM_COLORS <- NULL

# ==============================================================================
# Section 2: Helper Utilities (Formatting, File I/O, and Graphics Export)
# ==============================================================================

sanitize_token <- function(x) {
  gsub("[^A-Za-z0-9._-]+", "_", as.character(x))
}

format_pval <- function(p) {
  if (!is.finite(p)) return("NA")
  if (p < 1e-3) {
    formatC(p, format = "e", digits = 2)
  } else if (p < 0.01) {
    sprintf("%.4f", p)
  } else {
    sprintf("%.3f", p)
  }
}

format_pathway_display <- function(gs_name, wrap_width = 56L) {
  clean <- gsub("_", " ", as.character(gs_name), fixed = TRUE)
  if (!is.null(wrap_width) && is.finite(wrap_width) && wrap_width > 0L) {
    paste(strwrap(clean, width = as.integer(wrap_width)), collapse = "\n")
  } else {
    clean
  }
}

format_pathway_short <- function(gs_name, coll_label = NULL, max_chars = 42L) {
  s <- as.character(gs_name)
  if (!is.null(coll_label) && nzchar(coll_label)) {
    pref <- paste0("^", toupper(gsub("[^A-Za-z0-9]+", "", coll_label)), "_")
    s_strip <- sub(pref, "", s, ignore.case = TRUE)
    if (nzchar(s_strip)) s <- s_strip
  }
  s <- gsub("_", " ", s, fixed = TRUE)
  if (!is.null(max_chars) && nchar(s) > max_chars) {
    s <- paste0(substr(s, 1L, max_chars - 3L), "...")
  }
  s
}

get_stratum_palette <- function(stratum) {
  if (grepl("interaction", tolower(stratum))) {
    list(pos = COL_POS_INT, neg = COL_NEG_INT)
  } else {
    list(pos = COL_POS_MAIN, neg = COL_NEG_MAIN)
  }
}

get_polarity_labels <- function(stratum, predictor) {
  if (grepl("interaction", tolower(stratum))) {
    list(
      pos = sprintf("'%s' in TP53-MUT > WT (positively associated)", predictor),
      neg = sprintf("'%s' in TP53-WT > MUT (negatively associated)", predictor)
    )
  } else {
    list(
      pos = sprintf("'%s' (positively associated)", predictor),
      neg = sprintf("'%s' (negatively associated)", predictor)
    )
  }
}

assign_overlay_colors <- function(curve_keys, nes_vals, stratum,
                                  custom_colors = OVERLAY_CUSTOM_COLORS) {
  n_k <- length(curve_keys)
  pal_st <- get_stratum_palette(stratum)

  if (!is.null(custom_colors) && all(curve_keys %in% names(custom_colors))) {
    return(setNames(as.character(custom_colors[curve_keys]), curve_keys))
  }

  # Align warm/cool colors with NES sign for opposite-direction curves
  if (n_k == 2L && all(is.finite(nes_vals)) && (nes_vals[1] * nes_vals[2] < 0)) {
    cols <- ifelse(nes_vals >= 0, pal_st$pos, pal_st$neg)
    return(setNames(cols, curve_keys))
  }

  # Colorblind-friendly palette
  base_pal <- c(
    pal_st$pos, pal_st$neg,
    "#1B7837", "#762A83", "#E08214", "#35978F",
    "#8C510A", "#542788", "#C51B7D", "#4D4D4D"
  )
  base_pal <- unique(base_pal)
  cols <- rep_len(base_pal, n_k)
  setNames(cols, curve_keys)
}

#' Open a portable 600 DPI TIFF device across macOS, Linux, and Windows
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

#' Export a ggplot/cowplot object as vector PDF and 600 DPI LZW TIFF
save_pdf_and_tiff <- function(plot_obj, out_base, width, height, dpi = OUT_DPI) {
  pdf_file  <- paste0(out_base, ".pdf")
  tiff_file <- paste0(out_base, ".tiff")

  ggplot2::ggsave(
    filename  = pdf_file,
    plot      = plot_obj,
    width     = width,
    height    = height,
    units     = "in",
    bg        = "white",
    limitsize = FALSE
  )

  open_tiff_device(filename = tiff_file, width = width, height = height, dpi = dpi)
  tryCatch(print(plot_obj), finally = grDevices::dev.off())

  message(sprintf("  Saved plot: %s (.pdf, .tiff)", basename(out_base)))
  invisible(list(pdf = pdf_file, tiff = tiff_file))
}

# ==============================================================================
# Section 3: Discover and Filter Limma DEG Input Files
# ==============================================================================

message("\n============================================================")
message("  CSN Subunits Protein Abundance Targeted GSEA & Plot Pipeline")
message("  Project root   : ", BASE_DIR)
message("  DEG input root : ", DEG_ROOT)
message("  Output root    : ", OUT_ROOT)
message("  Ranking metric : limma moderated t-statistic")
message("  Database       : MSigDB via msigdbr ", as.character(utils::packageVersion("msigdbr")))
message("============================================================\n")

if (!dir.exists(DEG_ROOT)) {
  stop(
    "DEG input directory not found: ", DEG_ROOT,
    "\nPlease run CSN_subunits_protein_abundance_limma_DEG_75pct.R first.",
    call. = FALSE
  )
}

deg_files <- list.files(
  DEG_ROOT,
  pattern    = "_limma_DEG_predictor_.*\\.csv$",
  recursive  = TRUE,
  full.names = TRUE
)
deg_files <- deg_files[!grepl("^ALL_datasets_", basename(deg_files))]

if (length(deg_files) == 0L) {
  stop(
    "No per-predictor DEG result files found in: ", DEG_ROOT,
    "\nPlease run CSN_subunits_protein_abundance_limma_DEG_75pct.R first.",
    call. = FALSE
  )
}

parse_deg_path <- function(filepath) {
  fname <- tools::file_path_sans_ext(basename(filepath))
  m <- regmatches(
    fname,
    regexec("^(.+?)_(TP53_(?:all|interaction|MUT|WT))_limma_DEG_predictor_(.+)$",
            fname, perl = TRUE)
  )[[1]]
  if (length(m) == 4L) {
    return(data.frame(
      filepath = filepath,
      dataset  = m[2],
      stratum  = m[3],
      subunit  = m[4],
      stringsAsFactors = FALSE
    ))
  }
  NULL
}

file_info_list <- Filter(Negate(is.null), lapply(deg_files, parse_deg_path))
if (length(file_info_list) == 0L) {
  stop(
    "No DEG filenames matched expected pattern {DS}_{STRATUM}_limma_DEG_predictor_{PREDICTOR}.csv.",
    call. = FALSE
  )
}

file_info <- as.data.frame(data.table::rbindlist(file_info_list, use.names = TRUE))
avail_strata <- sort(unique(file_info$stratum))
avail_ds     <- sort(unique(file_info$dataset))
avail_preds  <- sort(unique(file_info$subunit))

message(sprintf("[Discovery] Found %d valid DEG files in %s", nrow(file_info), basename(DEG_ROOT)))
message(sprintf("  Available strata    : %s", paste(avail_strata, collapse = ", ")))
message(sprintf("  Available datasets  : %s", paste(avail_ds, collapse = ", ")))
message(sprintf("  Available predictors: %s", paste(avail_preds, collapse = ", ")))

# Apply user-specified filters with explicit missing-target warnings
if (!is.null(STRATA_TO_RUN)) {
  missing_st <- setdiff(STRATA_TO_RUN, avail_strata)
  if (length(missing_st) > 0L) {
    warning(sprintf("Requested stratum/strata not found: %s (available: %s)",
                    paste(missing_st, collapse = ", "),
                    paste(avail_strata, collapse = ", ")))
  }
  file_info <- file_info[file_info$stratum %in% STRATA_TO_RUN, , drop = FALSE]
  message(sprintf("[Filter] Strata     : %s", paste(STRATA_TO_RUN, collapse = ", ")))
}

if (!is.null(DATASETS_TO_RUN)) {
  missing_ds <- setdiff(DATASETS_TO_RUN, avail_ds)
  if (length(missing_ds) > 0L) {
    warning(sprintf("Requested dataset(s) not found: %s (available: %s)",
                    paste(missing_ds, collapse = ", "),
                    paste(avail_ds, collapse = ", ")))
  }
  file_info <- file_info[file_info$dataset %in% DATASETS_TO_RUN, , drop = FALSE]
  message(sprintf("[Filter] Datasets   : %s", paste(DATASETS_TO_RUN, collapse = ", ")))
}

if (!is.null(PREDICTORS_TO_RUN)) {
  missing_pr <- setdiff(PREDICTORS_TO_RUN, avail_preds)
  if (length(missing_pr) > 0L) {
    warning(sprintf("Requested predictor(s) not found: %s (available: %s)",
                    paste(missing_pr, collapse = ", "),
                    paste(avail_preds, collapse = ", ")))
  }
  file_info <- file_info[file_info$subunit %in% PREDICTORS_TO_RUN, , drop = FALSE]
  message(sprintf("[Filter] Predictors : %s", paste(PREDICTORS_TO_RUN, collapse = ", ")))
}

if (nrow(file_info) == 0L) {
  stop(
    "No DEG files remain after applying STRATA_TO_RUN / DATASETS_TO_RUN / PREDICTORS_TO_RUN. ",
    "Check Section 1a configuration (note: CCRCC, LSCC, OV exist in TP53_all only).",
    call. = FALSE
  )
}

# Preserve user-specified ordering of strata, datasets, and predictors
stratum_ord <- if (!is.null(STRATA_TO_RUN)) match(file_info$stratum, STRATA_TO_RUN) else rank(file_info$stratum)
dataset_ord <- if (!is.null(DATASETS_TO_RUN)) match(file_info$dataset, DATASETS_TO_RUN) else rank(file_info$dataset)
pred_ord    <- if (!is.null(PREDICTORS_TO_RUN)) match(file_info$subunit, PREDICTORS_TO_RUN) else rank(file_info$subunit)

file_info <- file_info[order(stratum_ord, dataset_ord, pred_ord), , drop = FALSE]
rownames(file_info) <- NULL

# Check if any specific (stratum, dataset, predictor) triplet is unavailable
if (!is.null(STRATA_TO_RUN) && !is.null(DATASETS_TO_RUN) && !is.null(PREDICTORS_TO_RUN)) {
  expected_grid <- expand.grid(
    stratum = STRATA_TO_RUN,
    dataset = DATASETS_TO_RUN,
    subunit = PREDICTORS_TO_RUN,
    stringsAsFactors = FALSE
  )
  expected_keys <- paste(expected_grid$stratum, expected_grid$dataset, expected_grid$subunit, sep = " | ")
  found_keys    <- paste(file_info$stratum, file_info$dataset, file_info$subunit, sep = " | ")
  absent_keys   <- setdiff(expected_keys, found_keys)
  if (length(absent_keys) > 0L) {
    warning(sprintf(
      "The following requested (stratum | dataset | predictor) combination(s) have no DEG file and will be skipped:\n  - %s",
      paste(absent_keys, collapse = "\n  - ")
    ))
  }
}

message(sprintf("\n[Selected] %d DEG file(s) matched user selection:", nrow(file_info)))
for (i in seq_len(nrow(file_info))) {
  message(sprintf("  %d. %s | %s | %s",
                  i, file_info$stratum[i], file_info$dataset[i], file_info$subunit[i]))
}

# ==============================================================================
# Section 4: Retrieve MSigDB Collections and Resolve Target Gene Sets
# ==============================================================================

fetch_msigdbr_collection <- function(coll_code, subcoll_code = NULL) {
  msig_formals <- names(formals(msigdbr::msigdbr))
  use_v10_api  <- "collection" %in% msig_formals

  if (use_v10_api) {
    if (is.null(subcoll_code)) {
      msigdbr::msigdbr(species = "Homo sapiens", collection = coll_code)
    } else {
      msigdbr::msigdbr(species = "Homo sapiens", collection = coll_code, subcollection = subcoll_code)
    }
  } else {
    if (is.null(subcoll_code)) {
      msigdbr::msigdbr(species = "Homo sapiens", category = coll_code)
    } else {
      msigdbr::msigdbr(species = "Homo sapiens", category = coll_code, subcategory = subcoll_code)
    }
  }
}

#' Resolve requested gene set names against an MSigDB collection
resolve_target_genesets <- function(requested, available_names, coll_label) {
  if (is.null(requested) || length(requested) == 0L) {
    return(available_names)
  }

  avail_upper    <- toupper(available_names)
  avail_noprefix <- toupper(sub("^[^_]+_", "", available_names))
  coll_pref      <- paste0(toupper(gsub("[^A-Za-z0-9]+", "", coll_label)), "_")

  resolved <- character(0)
  for (req in requested) {
    req_trim  <- trimws(as.character(req))
    req_upper <- toupper(req_trim)

    # 1. Exact match (case-sensitive)
    if (req_trim %in% available_names) {
      resolved <- c(resolved, req_trim)
      next
    }

    # 2. Case-insensitive exact match
    hit_ci <- which(avail_upper == req_upper)
    if (length(hit_ci) == 1L) {
      resolved <- c(resolved, available_names[hit_ci])
      next
    }

    # 3. Prefix-added match
    hit_pref <- which(avail_upper == paste0(coll_pref, req_upper))
    if (length(hit_pref) == 1L) {
      message(sprintf("  [Resolve] '%s' -> '%s'", req_trim, available_names[hit_pref]))
      resolved <- c(resolved, available_names[hit_pref])
      next
    }

    # 4. Unambiguous match ignoring leading collection prefix
    hit_np <- which(avail_noprefix == req_upper)
    if (length(hit_np) == 1L) {
      message(sprintf("  [Resolve] '%s' -> '%s'", req_trim, available_names[hit_np]))
      resolved <- c(resolved, available_names[hit_np])
      next
    }

    # 5. Unmatched: report fuzzy suggestions to assist troubleshooting
    suggestions <- unique(c(
      available_names[grepl(req_upper, avail_upper, fixed = TRUE)],
      available_names[agrep(req_upper, avail_upper, max.distance = 0.25)]
    ))
    sug_msg <- if (length(suggestions) > 0L) {
      paste0(" Closest matches: ", paste(utils::head(suggestions, 5L), collapse = ", "))
    } else {
      ""
    }
    stop(
      sprintf("Gene set '%s' not found in MSigDB collection '%s'.%s",
              req_trim, coll_label, sug_msg),
      call. = FALSE
    )
  }

  unique(resolved)
}

if (length(MSIGDB_TARGETS) == 0L) {
  stop("MSIGDB_TARGETS is empty. Specify at least one MSigDB collection in Section 1b.",
       call. = FALSE)
}

message("\n[MSigDB] Retrieving specified collection(s) and resolving target gene set(s) ...")
resolved_targets <- list()
collection_meta  <- character(0)

for (idx in seq_along(MSIGDB_TARGETS)) {
  spec         <- MSIGDB_TARGETS[[idx]]
  cat_label    <- spec$label
  coll_code    <- if (!is.null(spec$collection)) spec$collection else spec$category
  subcoll_code <- if (!is.null(spec$subcollection)) spec$subcollection else spec$subcategory
  req_gs       <- spec$gene_sets

  if (is.null(cat_label) || !nzchar(cat_label)) {
    cat_label <- if (is.null(subcoll_code)) coll_code else paste0(coll_code, "_", subcoll_code)
  }
  if (cat_label %in% names(resolved_targets)) {
    stop(sprintf("Duplicate collection label '%s' in MSIGDB_TARGETS. Assign a unique label to each entry.",
                 cat_label), call. = FALSE)
  }

  message(sprintf("  Fetching collection '%s' (collection = %s, subcollection = %s)",
                  cat_label, coll_code,
                  ifelse(is.null(subcoll_code), "ALL", subcoll_code)))

  msig_df <- fetch_msigdbr_collection(coll_code, subcoll_code)
  if (nrow(msig_df) == 0L) {
    stop(sprintf("No gene sets retrieved for collection '%s' (%s / %s).",
                 cat_label, coll_code, ifelse(is.null(subcoll_code), "ALL", subcoll_code)),
         call. = FALSE)
  }

  gs_list_full <- lapply(split(msig_df$gene_symbol, msig_df$gs_name), unique)
  target_gs    <- resolve_target_genesets(req_gs, names(gs_list_full), cat_label)

  meta_line <- sprintf(
    "Collection '%s' (%s / %s): %d total gene sets, %d target gene set(s) selected [%s]",
    cat_label, coll_code, ifelse(is.null(subcoll_code), "ALL", subcoll_code),
    length(gs_list_full), length(target_gs),
    paste(utils::head(target_gs, 5L), collapse = ", ")
  )
  message("  ", meta_line)

  resolved_targets[[cat_label]] <- list(
    label         = cat_label,
    collection    = coll_code,
    subcollection = subcoll_code,
    gs_list_full  = gs_list_full,
    target_gs     = target_gs
  )
  collection_meta <- c(collection_meta, meta_line)
}

# ==============================================================================
# Section 5: Core Ranking, Deterministic fgsea, and Running ES Calculation
# ==============================================================================

#' Read and deduplicate limma DEG file into ranked protein list
prepare_ranked_deg <- function(deg_filepath, ds_id, stratum, subunit) {
  deg_df <- as.data.frame(data.table::fread(deg_filepath, header = TRUE))

  n_samples_cohort <- if ("n_samples_total" %in% names(deg_df)) {
    as.integer(deg_df$n_samples_total[1])
  } else if ("n_samples" %in% names(deg_df)) {
    as.integer(max(deg_df$n_samples, na.rm = TRUE))
  } else {
    NA_integer_
  }

  # Exclude predictor-construct genes
  if ("is_predictor" %in% names(deg_df)) {
    deg_df <- deg_df[is.na(deg_df$is_predictor) | !as.logical(deg_df$is_predictor), , drop = FALSE]
  }

  if (!all(c("gene_symbol", "t_statistic") %in% names(deg_df))) {
    stop(sprintf("[%s|%s|%s] Missing 'gene_symbol' or 't_statistic' column in %s.",
                 ds_id, stratum, subunit, basename(deg_filepath)), call. = FALSE)
  }

  # Keep valid HGNC symbols and finite moderated t-statistics
  deg_df <- deg_df[
    !is.na(deg_df$gene_symbol) &
      nzchar(trimws(deg_df$gene_symbol)) &
      !grepl("^ENSG", deg_df$gene_symbol) &
      is.finite(deg_df$t_statistic),
    , drop = FALSE
  ]

  if (nrow(deg_df) == 0L) {
    return(NULL)
  }

  # Outcome-independent deduplication of duplicate HGNC gene symbols
  if (anyDuplicated(deg_df$gene_symbol)) {
    ord_n   <- if ("n_samples" %in% names(deg_df)) -as.numeric(deg_df$n_samples) else rep(0, nrow(deg_df))
    ord_ave <- if ("AveExpr" %in% names(deg_df))   -as.numeric(deg_df$AveExpr)   else rep(0, nrow(deg_df))
    ord_id  <- if ("ensembl_id_base" %in% names(deg_df)) as.character(deg_df$ensembl_id_base) else seq_len(nrow(deg_df))
    ord_n[!is.finite(ord_n)]     <- Inf
    ord_ave[!is.finite(ord_ave)] <- Inf
    deg_df <- deg_df[order(ord_n, ord_ave, ord_id), , drop = FALSE]
    deg_df <- deg_df[!duplicated(deg_df$gene_symbol), , drop = FALSE]
  }

  if (nrow(deg_df) < 50L) {
    warning(sprintf("[%s|%s|%s] Only %d genes after filtering (need >= 50). Skipping.",
                    ds_id, stratum, subunit, nrow(deg_df)))
    return(NULL)
  }

  # Deterministic sort matching GSEA ranking
  ranks <- setNames(as.numeric(deg_df$t_statistic), as.character(deg_df$gene_symbol))
  ranks <- sort(ranks, decreasing = TRUE)

  deg_ranked <- deg_df[match(names(ranks), deg_df$gene_symbol), , drop = FALSE]
  rownames(deg_ranked) <- NULL
  deg_ranked$rank <- seq_len(nrow(deg_ranked))

  n_ties <- sum(duplicated(ranks))
  if (n_ties > 0L) {
    message(sprintf("  [Note] %d exact tie(s) in moderated t-statistics (%.2f%%)",
                    n_ties, 100 * n_ties / length(ranks)))
  }

  list(
    ranks            = ranks,
    deg_ranked       = deg_ranked,
    n_samples_cohort = n_samples_cohort,
    n_ranked_genes   = length(ranks)
  )
}

#' Run deterministic serial multilevel fgsea on a ranked protein vector
run_fgsea_collection <- function(ranked_obj, ds_id, stratum, subunit,
                                 gs_list_full, target_gs, coll_label,
                                 full_collection_fdr = COMPUTE_COLLECTION_WIDE_FDR,
                                 min_size   = GSEA_MIN_SIZE,
                                 max_size   = GSEA_MAX_SIZE,
                                 n_perm     = GSEA_NPERM,
                                 seed       = GSEA_SEED,
                                 eps        = GSEA_EPS,
                                 gsea_param = GSEA_PARAM) {
  ranks <- ranked_obj$ranks
  pathways_to_test <- if (full_collection_fdr) {
    gs_list_full
  } else {
    gs_list_full[target_gs]
  }
  padj_scope <- if (full_collection_fdr) "collection-wide BH" else "target-subset BH"

  set.seed(seed)
  bpparam_serial <- BiocParallel::SerialParam(RNGseed = as.integer(seed))
  fgsea_dt <- fgsea::fgsea(
    pathways    = pathways_to_test,
    stats       = ranks,
    scoreType   = "std",
    minSize     = min_size,
    maxSize     = max_size,
    nPermSimple = n_perm,
    eps         = eps,
    gseaParam   = gsea_param,
    BPPARAM     = bpparam_serial
  )

  if (is.null(fgsea_dt) || nrow(fgsea_dt) == 0L) {
    return(NULL)
  }

  fgsea_df <- as.data.frame(fgsea_dt)
  le_list  <- fgsea_df$leadingEdge
  names(le_list) <- fgsea_df$pathway

  fgsea_df$leadingEdge <- vapply(
    le_list,
    function(x) paste(as.character(x), collapse = ";"),
    character(1)
  )

  fgsea_df$dataset             <- ds_id
  fgsea_df$stratum             <- stratum
  fgsea_df$csn_subunit         <- subunit
  fgsea_df$collection          <- coll_label
  fgsea_df$n_samples           <- ranked_obj$n_samples_cohort
  fgsea_df$n_ranked_genes      <- ranked_obj$n_ranked_genes
  fgsea_df$collection_n_tested <- nrow(fgsea_df)
  fgsea_df$padj_scope          <- padj_scope

  col_order <- c(
    "dataset", "stratum", "csn_subunit", "collection",
    "n_samples", "n_ranked_genes", "collection_n_tested", "padj_scope",
    "pathway", "pval", "padj", "log2err", "ES", "NES", "size", "leadingEdge"
  )
  col_order <- col_order[col_order %in% names(fgsea_df)]
  fgsea_df <- fgsea_df[, col_order, drop = FALSE]
  fgsea_df <- fgsea_df[order(fgsea_df$pval, -abs(fgsea_df$NES)), , drop = FALSE]
  rownames(fgsea_df) <- NULL

  list(
    table      = fgsea_df,
    le_list    = le_list,
    padj_scope = padj_scope,
    n_tested   = nrow(fgsea_df)
  )
}

#' Compute weighted GSEA Running Enrichment Score (RES) curve and source tables
compute_enrichment_profile <- function(ranked_obj, gs_genes, pathway_name,
                                       fgsea_row, le_genes,
                                       gsea_param = GSEA_PARAM) {
  ranks      <- ranked_obj$ranks
  deg_ranked <- ranked_obj$deg_ranked
  n_total    <- length(ranks)

  hit_idx <- which(names(ranks) %in% gs_genes)
  n_hits  <- length(hit_idx)
  n_miss  <- n_total - n_hits

  if (n_hits == 0L || n_miss <= 0L) {
    stop(sprintf("Invalid hit count (%d / %d) for gene set '%s'.",
                 n_hits, n_total, pathway_name), call. = FALSE)
  }

  # Exact weighted GSEA running-sum increments
  hit_weights <- abs(as.numeric(ranks[hit_idx]))^gsea_param
  nr_sum      <- sum(hit_weights)
  if (!is.finite(nr_sum) || nr_sum == 0) {
    hit_weights <- rep(1, n_hits)
    nr_sum      <- n_hits
  }
  r_adj <- hit_weights / nr_sum

  # Full per-rank running ES vector (ranks 1..N)
  step_vec          <- rep(-1 / n_miss, n_total)
  step_vec[hit_idx] <- r_adj
  res_at_rank       <- cumsum(step_vec)

  # Exact tops (after each hit) and bottoms (right before each hit)
  tops    <- res_at_rank[hit_idx]
  bottoms <- tops - r_adj

  # Compact piecewise-linear curve vertices
  vx <- c(0L, as.integer(rbind(hit_idx - 1L, hit_idx)), n_total)
  vy <- c(0,  as.numeric(rbind(bottoms, tops)),         0)
  keep_v <- c(TRUE, diff(vx) != 0L | abs(diff(vy)) > 1e-12)
  curve_vertices <- data.frame(
    x = vx[keep_v],
    y = vy[keep_v],
    stringsAsFactors = FALSE
  )

  # Identify peak/trough coordinates consistent with fgsea ES sign
  es_fgsea <- as.numeric(fgsea_row$ES[1])
  if (is.finite(es_fgsea) && es_fgsea >= 0) {
    j_peak     <- which.max(tops)
    peak_rank  <- as.integer(hit_idx[j_peak])
    es_checked <- as.numeric(tops[j_peak])
  } else {
    j_peak     <- which.min(bottoms)
    peak_rank  <- as.integer(hit_idx[j_peak] - 1L)
    es_checked <- as.numeric(bottoms[j_peak])
  }

  if (is.finite(es_fgsea) && abs(es_checked - es_fgsea) > 1e-5) {
    warning(sprintf(
      "[Check] Computed ES (%.6f) differed slightly from fgsea ES (%.6f) for '%s'.",
      es_checked, es_fgsea, pathway_name
    ))
  }

  # Zero-crossing rank of moderated t-statistic
  zero_cross_rank <- if (any(ranks > 0) && any(ranks < 0)) {
    as.integer(sum(ranks > 0))
  } else {
    NA_integer_
  }

  le_genes   <- if (is.null(le_genes)) character(0) else as.character(le_genes)
  is_hit_vec <- seq_len(n_total) %in% hit_idx
  is_le_vec  <- names(ranks) %in% le_genes

  # Complete ranked-list source table (all N proteins)
  keep_cols <- intersect(
    c("rank", "gene_symbol", "ensembl_id_base", "logFC", "AveExpr",
      "t_statistic", "p_value", "BH_FDR", "n_samples"),
    names(deg_ranked)
  )
  curve_data_full <- deg_ranked[, keep_cols, drop = FALSE]
  curve_data_full$is_hit          <- is_hit_vec
  curve_data_full$is_leading_edge <- is_le_vec
  curve_data_full$running_ES      <- res_at_rank

  # Matched gene-set members ordered by rank
  members_df <- curve_data_full[curve_data_full$is_hit, , drop = FALSE]
  rownames(members_df) <- NULL

  hits_df <- data.frame(
    rank            = hit_idx,
    gene_symbol     = names(ranks)[hit_idx],
    t_statistic     = as.numeric(ranks[hit_idx]),
    running_ES      = tops,
    is_leading_edge = is_le_vec[hit_idx],
    stringsAsFactors = FALSE
  )

  n_le   <- sum(is_le_vec)
  le_pct <- 100 * n_le / n_hits

  list(
    dataset             = as.character(fgsea_row$dataset[1]),
    stratum             = as.character(fgsea_row$stratum[1]),
    predictor           = as.character(fgsea_row$csn_subunit[1]),
    collection          = as.character(fgsea_row$collection[1]),
    pathway             = pathway_name,
    n_samples           = as.integer(fgsea_row$n_samples[1]),
    n_ranked_genes      = n_total,
    collection_n_tested = as.integer(fgsea_row$collection_n_tested[1]),
    padj_scope          = as.character(fgsea_row$padj_scope[1]),
    ES                  = es_fgsea,
    NES                 = as.numeric(fgsea_row$NES[1]),
    pval                = as.numeric(fgsea_row$pval[1]),
    padj                = as.numeric(fgsea_row$padj[1]),
    log2err             = as.numeric(fgsea_row$log2err[1]),
    size                = as.integer(fgsea_row$size[1]),
    n_leading_edge      = n_le,
    leading_edge_pct    = le_pct,
    peak_rank           = peak_rank,
    peak_ES             = es_checked,
    zero_cross_rank     = zero_cross_rank,
    leading_edge_genes  = le_genes,
    ranks               = ranks,
    curve_vertices      = curve_vertices,
    hits_df             = hits_df,
    curve_data_full     = curve_data_full,
    members_df          = members_df
  )
}

# ==============================================================================
# Section 6: GSEA Plot Builders
# ==============================================================================

#' Choose unobstructed corner for ES panel stats annotation
choose_stats_corner <- function(curve_vertices, n_genes, ylim, es_val) {
  y_lo   <- ylim[1]
  y_hi   <- ylim[2]
  y_span <- y_hi - y_lo

  # Define candidate corner rectangles covering ~42% width x ~34% height
  corners <- list(
    top_right = list(
      x = 0.98 * n_genes, y = y_hi - 0.04 * y_span,
      hjust = 1, vjust = 1,
      bx0 = 0.56 * n_genes, bx1 = n_genes,
      by0 = y_hi - 0.38 * y_span, by1 = y_hi,
      pref = if (es_val >= 0) 1.0 else 0.2
    ),
    bottom_left = list(
      x = 0.02 * n_genes, y = y_lo + 0.04 * y_span,
      hjust = 0, vjust = 0,
      bx0 = 0, bx1 = 0.44 * n_genes,
      by0 = y_lo, by1 = y_lo + 0.38 * y_span,
      pref = if (es_val < 0) 1.0 else 0.2
    ),
    top_left = list(
      x = 0.02 * n_genes, y = y_hi - 0.04 * y_span,
      hjust = 0, vjust = 1,
      bx0 = 0, bx1 = 0.44 * n_genes,
      by0 = y_hi - 0.38 * y_span, by1 = y_hi,
      pref = 0.1
    ),
    bottom_right = list(
      x = 0.98 * n_genes, y = y_lo + 0.04 * y_span,
      hjust = 1, vjust = 0,
      bx0 = 0.56 * n_genes, bx1 = n_genes,
      by0 = y_lo, by1 = y_lo + 0.38 * y_span,
      pref = 0.1
    )
  )

  # Sample points along curve to measure corner clearance
  x_eval <- seq(0, n_genes, length.out = 400L)
  y_eval <- stats::approx(curve_vertices$x, curve_vertices$y, xout = x_eval, ties = mean)$y

  scores <- vapply(corners, function(cn) {
    in_x <- x_eval >= cn$bx0 & x_eval <= cn$bx1
    y_sub <- y_eval[in_x]
    y_sub <- y_sub[is.finite(y_sub)]
    if (length(y_sub) == 0L) return(10 + cn$pref)
    overlap_n <- sum(y_sub >= cn$by0 & y_sub <= cn$by1)
    if (overlap_n == 0L) {
      dist_y <- if (cn$vjust == 1) min(cn$by0 - y_sub) else min(y_sub - cn$by1)
      return(5 + (dist_y / y_span) + cn$pref)
    }
    -(overlap_n / length(y_sub)) + 0.1 * cn$pref
  }, numeric(1))

  corners[[which.max(scores)]]
}

#' Build Broad-style GSEA enrichment plot (with or without stats box)
build_single_gsea_plot <- function(profile, show_stats = TRUE) {
  n_genes    <- profile$n_ranked_genes
  pol_labels <- get_polarity_labels(profile$stratum, profile$predictor)

  curve_df <- profile$curve_vertices
  hits_df  <- profile$hits_df
  ranks    <- profile$ranks

  # Shared x-axis breaks so vertical gridlines align seamlessly across panels
  x_breaks <- scales::pretty_breaks(n = 6)(c(0, n_genes))
  x_breaks <- x_breaks[x_breaks >= 0 & x_breaks <= n_genes]
  if (!(0 %in% x_breaks)) x_breaks <- c(0, x_breaks)

  # ---- Band 1: Running Enrichment Score (classic green Broad GSEA curve) -----
  y_max  <- max(0.05, max(curve_df$y, na.rm = TRUE))
  y_min  <- min(-0.05, min(curve_df$y, na.rm = TRUE))
  y_span <- max(0.10, y_max - y_min)
  ylim_es <- c(y_min - 0.10 * y_span, y_max + 0.12 * y_span)

  title_txt <- paste0("Enrichment plot: ", format_pathway_display(profile$pathway, wrap_width = 50L))
  n_sam_txt <- if (is.finite(profile$n_samples)) {
    sprintf("n = %d tumors; ", profile$n_samples)
  } else {
    ""
  }
  subtitle_txt <- sprintf(
    "CPTAC %s | %s | Predictor: %s (%s%s ranked proteins)",
    profile$dataset, profile$stratum, profile$predictor,
    n_sam_txt, scales::comma(n_genes)
  )

  p_es <- ggplot2::ggplot(curve_df, ggplot2::aes(x = x, y = y)) +
    ggplot2::geom_hline(yintercept = 0, color = "grey35", linewidth = 0.45) +
    ggplot2::geom_line(color = BROAD_CURVE_COLOR, linewidth = 1.25)

  if (isTRUE(show_stats)) {
    stats_lines <- c(
      sprintf("NES = %+.2f  (ES = %+.3f)", profile$NES, profile$ES),
      sprintf("Nominal P = %s", format_pval(profile$pval))
    )
    if (identical(profile$padj_scope, "collection-wide BH")) {
      stats_lines <- c(
        stats_lines,
        sprintf("FDR (BH, %s) = %s", profile$collection, format_pval(profile$padj))
      )
    } else if (profile$collection_n_tested > 1L) {
      stats_lines <- c(
        stats_lines,
        sprintf("FDR (BH, subset n=%d) = %s", profile$collection_n_tested, format_pval(profile$padj))
      )
    }
    stats_lines <- c(
      stats_lines,
      sprintf("Leading edge = %d / %d (%.1f%%)",
              profile$n_leading_edge, profile$size, profile$leading_edge_pct)
    )
    stats_text <- paste(stats_lines, collapse = "\n")
    corner     <- choose_stats_corner(curve_df, n_genes, ylim_es, profile$ES)

    p_es <- p_es +
      ggplot2::annotate(
        "text",
        x = corner$x, y = corner$y,
        label = stats_text,
        hjust = corner$hjust, vjust = corner$vjust,
        size = 3.1, color = "black", lineheight = 1.25
      )
  }

  p_es <- p_es +
    ggplot2::scale_x_continuous(
      limits = c(0, n_genes),
      breaks = x_breaks,
      expand = c(0.015, 0)
    ) +
    ggplot2::scale_y_continuous(
      limits = ylim_es,
      expand = c(0, 0),
      breaks = scales::pretty_breaks(n = 7),
      labels = function(v) sprintf("%.2f", v)
    ) +
    ggplot2::labs(
      title    = title_txt,
      subtitle = subtitle_txt,
      x        = NULL,
      y        = "Enrichment score (ES)"
    ) +
    ggplot2::theme_bw(base_size = 10.5) +
    ggplot2::theme(
      text                = ggplot2::element_text(color = "black"),
      plot.title.position = "panel",
      plot.title          = ggplot2::element_text(size = 11.4, face = "bold", color = "black",
                                                  hjust = 0.5, margin = ggplot2::margin(b = 2)),
      plot.subtitle       = ggplot2::element_text(size = 8.6, color = "grey20",
                                                  hjust = 0.5, margin = ggplot2::margin(b = 5)),
      axis.title.y        = ggplot2::element_text(size = 9.6, color = "black",
                                                  margin = ggplot2::margin(r = 6)),
      axis.text.y         = ggplot2::element_text(size = 8.6, color = "black"),
      axis.ticks.y        = ggplot2::element_line(color = "grey35", linewidth = 0.4),
      axis.title.x        = ggplot2::element_blank(),
      axis.text.x         = ggplot2::element_blank(),
      axis.ticks.x        = ggplot2::element_blank(),
      axis.ticks.length.x = grid::unit(0, "pt"),
      panel.border        = ggplot2::element_rect(color = "grey45", fill = NA, linewidth = 0.55),
      panel.grid.major    = ggplot2::element_line(color = "grey86", linewidth = 0.35, linetype = "dotted"),
      panel.grid.minor    = ggplot2::element_blank(),
      panel.background    = ggplot2::element_rect(fill = "white", colour = NA),
      plot.background     = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin         = ggplot2::margin(t = 8, r = 12, b = 0, l = 8)
    )

  # ---- Band 2: Solid Black Hits Barcode + Classic Red-White-Blue Color Bar ---
  n_bins   <- min(as.integer(RANK_GRADIENT_BINS), n_genes)
  edges    <- seq(0, n_genes, length.out = n_bins + 1L)
  bin_id   <- pmin(n_bins, pmax(1L, as.integer(ceiling(seq_len(n_genes) * n_bins / n_genes))))
  bin_mean <- tapply(as.numeric(ranks), bin_id, mean, na.rm = TRUE)
  grad_df  <- data.frame(
    xmin   = edges[as.integer(names(bin_mean))],
    xmax   = edges[as.integer(names(bin_mean)) + 1L],
    mean_t = as.numeric(bin_mean),
    stringsAsFactors = FALSE
  )

  t_lim <- as.numeric(stats::quantile(abs(ranks), probs = 0.99, na.rm = TRUE))
  if (!is.finite(t_lim) || t_lim <= 0) t_lim <- max(abs(ranks), na.rm = TRUE)
  if (!is.finite(t_lim) || t_lim <= 0) t_lim <- 1

  n_hits  <- nrow(hits_df)
  tick_lw <- if (n_hits > 250L) 0.28 else if (n_hits > 120L) 0.38 else 0.48

  p_hits <- ggplot2::ggplot() +
    ggplot2::geom_rect(
      data = grad_df,
      ggplot2::aes(xmin = xmin, xmax = xmax, ymin = 0.00, ymax = 0.25, fill = mean_t),
      color = NA
    ) +
    ggplot2::scale_fill_gradientn(
      colours = BROAD_GRADIENT_PALETTE,
      limits  = c(-t_lim, t_lim),
      oob     = scales::squish,
      guide   = "none"
    ) +
    ggplot2::geom_segment(
      data = hits_df,
      ggplot2::aes(x = rank, xend = rank, y = 0.28, yend = 0.98),
      color = "black", linewidth = tick_lw, alpha = 0.95
    ) +
    ggplot2::scale_x_continuous(limits = c(0, n_genes), expand = c(0.015, 0)) +
    ggplot2::scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_bw(base_size = 10.5) +
    ggplot2::theme(
      axis.title          = ggplot2::element_blank(),
      axis.text           = ggplot2::element_blank(),
      axis.ticks          = ggplot2::element_blank(),
      axis.ticks.length.x = grid::unit(0, "pt"),
      axis.ticks.length.y = grid::unit(0, "pt"),
      panel.border        = ggplot2::element_rect(color = "grey45", fill = NA, linewidth = 0.55),
      panel.grid          = ggplot2::element_blank(),
      panel.background    = ggplot2::element_rect(fill = "white", colour = NA),
      plot.background     = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin         = ggplot2::margin(t = 0, r = 12, b = 0, l = 8)
    )

  # ---- Band 3: Classic Grey Ranked List Metric (limma Moderated t) -----------
  rank_df <- data.frame(
    rank   = seq_len(n_genes),
    t_stat = as.numeric(ranks),
    stringsAsFactors = FALSE
  )
  # Thin rank-metric bars for compact vector PDF
  if (n_genes > 1200L) {
    keep_idx <- unique(c(
      1L,
      as.integer(round(seq(1, n_genes, length.out = 1000L))),
      if (is.finite(profile$zero_cross_rank)) c(profile$zero_cross_rank, min(n_genes, profile$zero_cross_rank + 1L)) else integer(0),
      n_genes
    ))
    keep_idx <- sort(keep_idx[keep_idx >= 1L & keep_idx <= n_genes])
    rank_plot_df <- rank_df[keep_idx, , drop = FALSE]
  } else {
    rank_plot_df <- rank_df
  }

  y_t_min  <- min(0, min(rank_df$t_stat, na.rm = TRUE))
  y_t_max  <- max(0, max(rank_df$t_stat, na.rm = TRUE))
  y_t_span <- max(1e-3, y_t_max - y_t_min)
  ylim_t   <- c(y_t_min - 0.20 * y_t_span, y_t_max + 0.20 * y_t_span)

  p_rank <- ggplot2::ggplot(rank_plot_df, ggplot2::aes(x = rank, y = t_stat)) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = pmin(t_stat, 0), ymax = pmax(t_stat, 0)),
      fill = BROAD_METRIC_FILL, color = NA
    )

  if (is.finite(profile$zero_cross_rank)) {
    zc <- profile$zero_cross_rank
    zc_hjust <- if (zc < 0.20 * n_genes) 0 else if (zc > 0.80 * n_genes) 1 else 0.5
    zc_x     <- if (zc < 0.20 * n_genes) zc + 0.015 * n_genes else if (zc > 0.80 * n_genes) zc - 0.015 * n_genes else zc
    p_rank <- p_rank +
      ggplot2::geom_vline(xintercept = zc, color = "grey45",
                          linetype = "dashed", linewidth = 0.45) +
      ggplot2::annotate(
        "text",
        x = zc_x, y = -0.05 * y_t_span,
        label = sprintf("Zero cross at %s", scales::comma(zc)),
        hjust = zc_hjust, vjust = 1, size = 2.8, color = "black"
      )
  }

  p_rank <- p_rank +
    ggplot2::annotate(
      "text",
      x = 0.015 * n_genes, y = ylim_t[2] - 0.03 * (ylim_t[2] - ylim_t[1]),
      label = pol_labels$pos,
      hjust = 0, vjust = 1, size = 2.85, color = BROAD_POS_LABEL_COLOR
    ) +
    ggplot2::annotate(
      "text",
      x = 0.985 * n_genes, y = ylim_t[1] + 0.03 * (ylim_t[2] - ylim_t[1]),
      label = pol_labels$neg,
      hjust = 1, vjust = 0, size = 2.85, color = BROAD_NEG_LABEL_COLOR
    ) +
    ggplot2::scale_x_continuous(
      limits = c(0, n_genes),
      breaks = x_breaks,
      expand = c(0.015, 0),
      labels = scales::comma
    ) +
    ggplot2::scale_y_continuous(
      limits = ylim_t,
      expand = c(0, 0),
      breaks = scales::pretty_breaks(n = 6)
    ) +
    ggplot2::labs(
      x = "Rank in Ordered Dataset",
      y = "Ranked list metric (Moderated t)"
    ) +
    ggplot2::theme_bw(base_size = 10.5) +
    ggplot2::theme(
      text             = ggplot2::element_text(color = "black"),
      axis.title.x     = ggplot2::element_text(size = 9.6, color = "black",
                                               margin = ggplot2::margin(t = 5)),
      axis.title.y     = ggplot2::element_text(size = 9.2, color = "black",
                                               margin = ggplot2::margin(r = 6)),
      axis.text        = ggplot2::element_text(size = 8.6, color = "black"),
      axis.ticks       = ggplot2::element_line(color = "grey35", linewidth = 0.4),
      panel.border     = ggplot2::element_rect(color = "grey45", fill = NA, linewidth = 0.55),
      panel.grid.major = ggplot2::element_line(color = "grey86", linewidth = 0.35, linetype = "dotted"),
      panel.grid.minor = ggplot2::element_blank(),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.background  = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin      = ggplot2::margin(t = 0, r = 12, b = 3, l = 8)
    )

  # ---- Band 4: Classic Centered Boxed Broad GSEA Legend ----------------------
  p_leg <- ggplot2::ggplot() +
    ggplot2::annotate(
      "rect",
      xmin = 0.03, xmax = 0.97, ymin = 0.14, ymax = 0.86,
      fill = "white", color = "black", linewidth = 0.55
    ) +
    ggplot2::annotate(
      "segment",
      x = 0.070, xend = 0.125, y = 0.50, yend = 0.50,
      color = BROAD_CURVE_COLOR, linewidth = 1.45
    ) +
    ggplot2::annotate(
      "text",
      x = 0.140, y = 0.50, label = "Enrichment profile",
      hjust = 0, vjust = 0.5, size = 3.0, color = "black"
    ) +
    ggplot2::annotate(
      "segment",
      x = 0.420, xend = 0.465, y = 0.50, yend = 0.50,
      color = "black", linewidth = 0.9
    ) +
    ggplot2::annotate(
      "text",
      x = 0.480, y = 0.50, label = "Hits",
      hjust = 0, vjust = 0.5, size = 3.0, color = "black"
    ) +
    ggplot2::annotate(
      "segment",
      x = 0.580, xend = 0.635, y = 0.50, yend = 0.50,
      color = BROAD_METRIC_FILL, linewidth = 1.15
    ) +
    ggplot2::annotate(
      "text",
      x = 0.650, y = 0.50, label = "Ranking metric scores",
      hjust = 0, vjust = 0.5, size = 3.0, color = "black"
    ) +
    ggplot2::scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    ggplot2::theme_void() +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin     = ggplot2::margin(t = 2, r = 12, b = 6, l = 8)
    )

  # Stack seamlessly inside one aligned Broad GSEA figure frame
  cowplot::plot_grid(
    p_es, p_hits, p_rank, p_leg,
    ncol        = 1,
    align       = "v",
    axis        = "lr",
    rel_heights = c(0.47, 0.14, 0.31, 0.08)
  )
}

#' Build multi-curve overlay GSEA plot (predictors or gene sets)
build_overlay_gsea_plot <- function(profile_list,
                                    mode = c("predictors", "genesets"),
                                    stratum, dataset, coll_label, fixed_name) {
  mode     <- match.arg(mode)
  n_curves <- length(profile_list)
  if (n_curves < 2L) return(NULL)

  curve_keys <- vapply(
    profile_list,
    function(pr) if (mode == "predictors") pr$predictor else pr$pathway,
    character(1)
  )
  nes_vals    <- vapply(profile_list, function(pr) pr$NES, numeric(1))
  n_genes_vec <- vapply(profile_list, function(pr) pr$n_ranked_genes, integer(1))
  same_n      <- (length(unique(n_genes_vec)) == 1L)
  x_max       <- if (same_n) n_genes_vec[1] else 100

  col_map <- assign_overlay_colors(curve_keys, nes_vals, stratum)

  # Build combined curve, peak, hit, and legend label data frames
  curve_chunks <- vector("list", n_curves)
  peak_chunks  <- vector("list", n_curves)
  hit_chunks   <- vector("list", n_curves)
  legend_lbls  <- setNames(character(n_curves), curve_keys)
  track_lbls   <- setNames(character(n_curves), curve_keys)

  for (k in seq_len(n_curves)) {
    pr  <- profile_list[[k]]
    key <- curve_keys[k]
    n_k <- pr$n_ranked_genes

    x_scale <- if (same_n) 1 else (100 / n_k)
    cv <- pr$curve_vertices
    curve_chunks[[k]] <- data.frame(
      curve_key = key,
      x         = cv$x * x_scale,
      y         = cv$y,
      stringsAsFactors = FALSE
    )

    peak_chunks[[k]] <- data.frame(
      curve_key = key,
      x         = pr$peak_rank * x_scale,
      y         = pr$peak_ES,
      stringsAsFactors = FALSE
    )

    hd <- pr$hits_df
    hit_chunks[[k]] <- data.frame(
      curve_key       = key,
      x               = hd$rank * x_scale,
      is_leading_edge = hd$is_leading_edge,
      stringsAsFactors = FALSE
    )

    disp_key <- if (mode == "predictors") {
      key
    } else {
      format_pathway_short(key, coll_label = coll_label, max_chars = 36L)
    }
    track_lbls[key] <- disp_key

    fdr_part <- if (identical(pr$padj_scope, "collection-wide BH")) {
      sprintf(", FDR = %s", format_pval(pr$padj))
    } else if (pr$collection_n_tested > 1L) {
      sprintf(", FDR(sub) = %s", format_pval(pr$padj))
    } else {
      ""
    }
    legend_lbls[key] <- sprintf(
      "%s  |  NES = %+.2f, P = %s%s  (LE: %d/%d)",
      disp_key, pr$NES, format_pval(pr$pval), fdr_part,
      pr$n_leading_edge, pr$size
    )
  }

  all_curves <- as.data.frame(data.table::rbindlist(curve_chunks, use.names = TRUE))
  all_peaks  <- as.data.frame(data.table::rbindlist(peak_chunks, use.names = TRUE))
  all_hits   <- as.data.frame(data.table::rbindlist(hit_chunks, use.names = TRUE))

  all_curves$curve_key <- factor(all_curves$curve_key, levels = curve_keys)
  all_peaks$curve_key  <- factor(all_peaks$curve_key, levels = curve_keys)
  # Stack barcode tracks from top (first item) to bottom (last item)
  all_hits$track_idx   <- match(all_hits$curve_key, rev(curve_keys))
  all_hits$curve_key   <- factor(all_hits$curve_key, levels = curve_keys)

  y_max  <- max(0.05, max(all_curves$y, na.rm = TRUE))
  y_min  <- min(-0.05, min(all_curves$y, na.rm = TRUE))
  y_span <- max(0.10, y_max - y_min)
  ylim_es <- c(y_min - 0.12 * y_span, y_max + 0.12 * y_span)

  n_sam_vals <- unique(vapply(profile_list, function(pr) pr$n_samples, integer(1)))
  n_sam_txt  <- if (length(n_sam_vals) == 1L && is.finite(n_sam_vals)) {
    sprintf("n = %d tumors; ", n_sam_vals)
  } else {
    ""
  }
  rank_txt <- if (same_n) {
    sprintf("%s ranked proteins", scales::comma(n_genes_vec[1]))
  } else {
    sprintf("%s-%s ranked proteins", scales::comma(min(n_genes_vec)), scales::comma(max(n_genes_vec)))
  }

  if (mode == "predictors") {
    title_txt    <- format_pathway_display(fixed_name, wrap_width = 58L)
    subtitle_txt <- sprintf(
      "CPTAC %s | %s | MSigDB %s (%s%s)",
      dataset, stratum, coll_label, n_sam_txt, rank_txt
    )
  } else {
    title_txt    <- sprintf("CPTAC %s | %s | Predictor: %s", dataset, stratum, fixed_name)
    subtitle_txt <- sprintf(
      "MSigDB %s Selected Gene Sets (%s%s)",
      coll_label, n_sam_txt, rank_txt
    )
  }

  # ---- Top panel: overlaid Running ES curves ---------------------------------
  p_top <- ggplot2::ggplot(all_curves, ggplot2::aes(x = x, y = y, color = curve_key)) +
    ggplot2::geom_hline(yintercept = 0, color = "grey45", linewidth = 0.45, linetype = "dashed") +
    ggplot2::geom_line(linewidth = 1.05) +
    ggplot2::geom_point(
      data = all_peaks,
      ggplot2::aes(x = x, y = y, fill = curve_key),
      shape = 21, color = "white", size = 2.6, stroke = 0.7,
      inherit.aes = FALSE, show.legend = FALSE
    ) +
    ggplot2::scale_color_manual(
      values = col_map,
      labels = legend_lbls,
      name   = NULL
    ) +
    ggplot2::scale_fill_manual(values = col_map, guide = "none") +
    ggplot2::scale_x_continuous(limits = c(0, x_max), expand = c(0.01, 0)) +
    ggplot2::scale_y_continuous(
      limits = ylim_es,
      expand = c(0, 0),
      breaks = scales::pretty_breaks(n = 6)
    ) +
    ggplot2::guides(
      color = ggplot2::guide_legend(
        ncol = 1,
        override.aes = list(linewidth = 1.6)
      )
    ) +
    ggplot2::labs(
      title    = title_txt,
      subtitle = subtitle_txt,
      x        = NULL,
      y        = "Enrichment Score (ES)"
    ) +
    ggplot2::theme_classic(base_size = 10.5) +
    ggplot2::theme(
      text                 = ggplot2::element_text(color = "black"),
      plot.title.position  = "plot",
      plot.title           = ggplot2::element_text(size = 11.4, face = "bold", color = "black",
                                                   hjust = 0, margin = ggplot2::margin(b = 3)),
      plot.subtitle        = ggplot2::element_text(size = 9.0, color = "black",
                                                   hjust = 0, margin = ggplot2::margin(b = 5)),
      legend.position      = "top",
      legend.justification = "left",
      legend.direction     = "vertical",
      legend.box.just      = "left",
      legend.text          = ggplot2::element_text(size = 8.4, color = "black"),
      legend.key.width     = grid::unit(1.1, "lines"),
      legend.key.height    = grid::unit(0.85, "lines"),
      legend.margin        = ggplot2::margin(t = 0, r = 0, b = 3, l = 0),
      axis.title.y         = ggplot2::element_text(size = 9.8, face = "bold", color = "black",
                                                   margin = ggplot2::margin(r = 6)),
      axis.text.y          = ggplot2::element_text(size = 8.8, color = "black"),
      axis.text.x          = ggplot2::element_blank(),
      axis.ticks.x         = ggplot2::element_blank(),
      axis.line            = ggplot2::element_blank(),
      panel.border         = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.65),
      panel.grid.major.y   = ggplot2::element_line(color = "grey92", linewidth = 0.3),
      panel.background     = ggplot2::element_rect(fill = "white", colour = NA),
      plot.background      = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin          = ggplot2::margin(t = 8, r = 14, b = 1.5, l = 8)
    )

  # ---- Bottom panel: stacked per-curve barcode hit tracks --------------------
  hits_non_le <- all_hits[!all_hits$is_leading_edge, , drop = FALSE]
  hits_le     <- all_hits[all_hits$is_leading_edge, , drop = FALSE]

  med_hits <- stats::median(vapply(profile_list, function(pr) pr$size, integer(1)))
  tick_lw  <- if (med_hits > 250) 0.25 else if (med_hits > 120) 0.34 else 0.44

  p_tracks <- ggplot2::ggplot()

  if (n_curves > 1L) {
    div_y <- seq(1.5, n_curves - 0.5, by = 1)
    p_tracks <- p_tracks +
      ggplot2::geom_hline(yintercept = div_y, color = "grey75", linewidth = 0.35)
  }
  if (nrow(hits_non_le) > 0L) {
    p_tracks <- p_tracks +
      ggplot2::geom_segment(
        data = hits_non_le,
        ggplot2::aes(x = x, xend = x, y = track_idx - 0.40, yend = track_idx + 0.40),
        color = "grey65", linewidth = tick_lw * 0.85, alpha = 0.65
      )
  }
  if (nrow(hits_le) > 0L) {
    p_tracks <- p_tracks +
      ggplot2::geom_segment(
        data = hits_le,
        ggplot2::aes(x = x, xend = x, y = track_idx - 0.42, yend = track_idx + 0.42,
                     color = curve_key),
        linewidth = tick_lw, alpha = 0.95, show.legend = FALSE
      ) +
      ggplot2::scale_color_manual(values = col_map, guide = "none")
  }

  x_lab_txt <- if (same_n) {
    "Rank in Ordered Protein List (High to Low Moderated t-statistic)"
  } else {
    "Normalized Rank in Ordered Protein List (%, High to Low Moderated t-statistic)"
  }
  x_fmt <- if (same_n) scales::comma else function(v) paste0(v, "%")

  p_tracks <- p_tracks +
    ggplot2::scale_x_continuous(
      limits = c(0, x_max),
      expand = c(0.01, 0),
      labels = x_fmt
    ) +
    ggplot2::scale_y_continuous(
      limits = c(0.5, n_curves + 0.5),
      breaks = seq_len(n_curves),
      labels = unname(track_lbls[rev(curve_keys)]),
      expand = c(0, 0)
    ) +
    ggplot2::labs(
      x       = x_lab_txt,
      y       = NULL,
      caption = "Colored barcode ticks denote leading-edge proteins; grey ticks denote non-leading-edge gene set members."
    ) +
    ggplot2::theme_classic(base_size = 10.5) +
    ggplot2::theme(
      text             = ggplot2::element_text(color = "black"),
      axis.title.x     = ggplot2::element_text(size = 9.6, face = "bold", color = "black",
                                               margin = ggplot2::margin(t = 5)),
      axis.text.x      = ggplot2::element_text(size = 8.6, color = "black"),
      axis.text.y      = ggplot2::element_text(size = 8.6, face = "bold", color = "black"),
      axis.ticks.y     = ggplot2::element_blank(),
      axis.line        = ggplot2::element_blank(),
      plot.caption     = ggplot2::element_text(size = 7.8, color = "grey30", hjust = 1,
                                               margin = ggplot2::margin(t = 6)),
      panel.border     = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.65),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.background  = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin      = ggplot2::margin(t = 1.5, r = 14, b = 6, l = 8)
    )

  top_h   <- 3.70 + 0.25 * n_curves
  bot_h   <- 0.85 + 0.36 * n_curves
  total_h <- top_h + bot_h

  # Gently widen canvas if comparing long gene set names
  plot_w <- if (mode == "genesets") {
    max(OVERLAY_PLOT_WIDTH, 7.8)
  } else {
    OVERLAY_PLOT_WIDTH
  }

  combined_plot <- cowplot::plot_grid(
    p_top, p_tracks,
    ncol        = 1,
    align       = "v",
    axis        = "lr",
    rel_heights = c(top_h, bot_h) / total_h
  )

  list(plot = combined_plot, width = plot_w, height = total_h)
}

#' Build wide per-gene comparison table across predictors
build_leading_edge_comparison_table <- function(profile_list) {
  preds     <- vapply(profile_list, function(pr) pr$predictor, character(1))
  all_genes <- unique(unlist(lapply(profile_list, function(pr) pr$members_df$gene_symbol)))
  if (length(all_genes) == 0L) return(NULL)

  out_df <- data.frame(gene_symbol = all_genes, stringsAsFactors = FALSE)
  le_mat <- matrix(FALSE, nrow = length(all_genes), ncol = length(preds),
                   dimnames = list(all_genes, preds))
  present_mat <- matrix(FALSE, nrow = length(all_genes), ncol = length(preds),
                        dimnames = list(all_genes, preds))

  for (k in seq_along(profile_list)) {
    pr   <- profile_list[[k]]
    pred <- preds[k]
    mdf  <- pr$members_df
    idx  <- match(all_genes, mdf$gene_symbol)

    present_mat[, k] <- !is.na(idx)
    le_vec <- ifelse(!is.na(idx), as.logical(mdf$is_leading_edge[idx]), FALSE)
    le_mat[, k] <- le_vec

    out_df[[paste0("rank_", pred)]]            <- ifelse(!is.na(idx), mdf$rank[idx], NA_integer_)
    if ("logFC" %in% names(mdf)) {
      out_df[[paste0("logFC_", pred)]]         <- ifelse(!is.na(idx), mdf$logFC[idx], NA_real_)
    }
    out_df[[paste0("t_statistic_", pred)]]     <- ifelse(!is.na(idx), mdf$t_statistic[idx], NA_real_)
    if ("p_value" %in% names(mdf)) {
      out_df[[paste0("p_value_", pred)]]       <- ifelse(!is.na(idx), mdf$p_value[idx], NA_real_)
    }
    if ("BH_FDR" %in% names(mdf)) {
      out_df[[paste0("BH_FDR_", pred)]]        <- ifelse(!is.na(idx), mdf$BH_FDR[idx], NA_real_)
    }
    out_df[[paste0("running_ES_", pred)]]      <- ifelse(!is.na(idx), mdf$running_ES[idx], NA_real_)
    out_df[[paste0("is_leading_edge_", pred)]] <- le_vec
  }

  out_df$n_predictors_present      <- as.integer(rowSums(present_mat))
  out_df$n_predictors_leading_edge <- as.integer(rowSums(le_mat))
  out_df$leading_edge_predictors   <- apply(le_mat, 1, function(r) {
    hits <- preds[r]
    if (length(hits) == 0L) "" else paste(hits, collapse = ";")
  })

  # Place summary columns immediately after gene_symbol
  lead_cols  <- c("gene_symbol", "n_predictors_present",
                  "n_predictors_leading_edge", "leading_edge_predictors")
  other_cols <- setdiff(names(out_df), lead_cols)
  out_df     <- out_df[, c(lead_cols, other_cols), drop = FALSE]

  # Sort by leading-edge count then first predictor rank
  first_rank_col <- paste0("rank_", preds[1])
  ord_rank <- out_df[[first_rank_col]]
  ord_rank[is.na(ord_rank)] <- Inf
  out_df <- out_df[order(-out_df$n_predictors_leading_edge, ord_rank), , drop = FALSE]
  rownames(out_df) <- NULL

  out_df
}

#' Extract a concise one-row summary data.frame from a profile object
profile_to_summary_row <- function(profile) {
  data.frame(
    dataset             = profile$dataset,
    stratum             = profile$stratum,
    csn_subunit         = profile$predictor,
    collection          = profile$collection,
    n_samples           = profile$n_samples,
    n_ranked_genes      = profile$n_ranked_genes,
    collection_n_tested = profile$collection_n_tested,
    padj_scope          = profile$padj_scope,
    pathway             = profile$pathway,
    size                = profile$size,
    n_leading_edge      = profile$n_leading_edge,
    leading_edge_pct    = round(profile$leading_edge_pct, 2),
    peak_rank           = profile$peak_rank,
    zero_cross_rank     = profile$zero_cross_rank,
    ES                  = profile$ES,
    NES                 = profile$NES,
    pval                = profile$pval,
    padj                = profile$padj,
    log2err             = profile$log2err,
    leadingEdge         = paste(profile$leading_edge_genes, collapse = ";"),
    stringsAsFactors    = FALSE
  )
}

# ==============================================================================
# Section 7: Execute Targeted GSEA, Data Export, and Plot Generation
# ==============================================================================

message("\n============================================================")
message("  Running Targeted Preranked GSEA & Generating Figures")
message(sprintf("  Collections          : %s", paste(names(resolved_targets), collapse = ", ")))
message(sprintf("  Gene set size filter : [%d, %d]", GSEA_MIN_SIZE, GSEA_MAX_SIZE))
message(sprintf("  nPermSimple = %d | eps = %g | gseaParam = %g | Seed = %d",
                GSEA_NPERM, GSEA_EPS, GSEA_PARAM, GSEA_SEED))
message(sprintf("  FDR mode             : %s",
                ifelse(COMPUTE_COLLECTION_WIDE_FDR,
                       "Collection-wide BH (consistent with full GSEA pipeline)",
                       "Target-subset only")))
message("============================================================\n")

all_profiles     <- list()
summary_rows     <- list()
total_jobs       <- nrow(file_info) * length(resolved_targets)
job_counter      <- 0L

for (i in seq_len(nrow(file_info))) {
  fi       <- file_info[i, ]
  ds_id    <- fi$dataset
  stratum  <- fi$stratum
  subunit  <- fi$subunit
  deg_file <- fi$filepath

  ranked_obj <- tryCatch(
    prepare_ranked_deg(deg_file, ds_id = ds_id, stratum = stratum, subunit = subunit),
    error = function(e) {
      message(sprintf("[ERROR] Failed to prepare DEG file (%s | %s | %s): %s",
                      ds_id, stratum, subunit, conditionMessage(e)))
      NULL
    }
  )
  if (is.null(ranked_obj)) next

  out_dir <- file.path(OUT_ROOT, stratum, ds_id)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  for (coll_label in names(resolved_targets)) {
    job_counter <- job_counter + 1L
    tinfo       <- resolved_targets[[coll_label]]
    gs_full     <- tinfo$gs_list_full
    target_gs   <- tinfo$target_gs

    message(sprintf("[%d/%d] %s | %s | %s | Collection: %s (%d target gene set(s))",
                    job_counter, total_jobs, ds_id, stratum, subunit,
                    coll_label, length(target_gs)))

    gsea_out <- tryCatch(
      run_fgsea_collection(
        ranked_obj          = ranked_obj,
        ds_id               = ds_id,
        stratum             = stratum,
        subunit             = subunit,
        gs_list_full        = gs_full,
        target_gs           = target_gs,
        coll_label          = coll_label,
        full_collection_fdr = COMPUTE_COLLECTION_WIDE_FDR
      ),
      error = function(e) {
        message(sprintf("  ERROR in fgsea: %s", conditionMessage(e)))
        NULL
      }
    )

    if (is.null(gsea_out) || nrow(gsea_out$table) == 0L) {
      message("  No fgsea results returned (all gene sets may be outside size filter).")
      next
    }

    if (COMPUTE_COLLECTION_WIDE_FDR && SAVE_FULL_COLLECTION_GSEA_CSV) {
      coll_csv <- file.path(
        out_dir,
        sprintf("%s_%s_GSEA_%s_full_collection_predictor_%s.csv",
                sanitize_token(ds_id), sanitize_token(stratum),
                sanitize_token(coll_label), sanitize_token(subunit))
      )
      data.table::fwrite(gsea_out$table, coll_csv)
    }

    res_tbl <- gsea_out$table

    for (gs_name in target_gs) {
      row_idx <- which(res_tbl$pathway == gs_name)
      if (length(row_idx) == 0L) {
        n_ov <- length(intersect(names(ranked_obj$ranks), gs_full[[gs_name]]))
        message(sprintf(
          "  [Skip] Gene set '%s' not in fgsea output (overlap = %d; size filter = [%d, %d]).",
          gs_name, n_ov, GSEA_MIN_SIZE, GSEA_MAX_SIZE
        ))
        next
      }

      fg_row   <- res_tbl[row_idx[1], , drop = FALSE]
      le_genes <- gsea_out$le_list[[gs_name]]

      profile <- tryCatch(
        compute_enrichment_profile(
          ranked_obj   = ranked_obj,
          gs_genes     = gs_full[[gs_name]],
          pathway_name = gs_name,
          fgsea_row    = fg_row,
          le_genes     = le_genes,
          gsea_param   = GSEA_PARAM
        ),
        error = function(e) {
          message(sprintf("  ERROR computing profile for '%s': %s",
                          gs_name, conditionMessage(e)))
          NULL
        }
      )
      if (is.null(profile)) next

      message(sprintf(
        "  -> %s | NES = %+.2f | ES = %+.3f | P = %s | FDR = %s | LE = %d/%d",
        gs_name, profile$NES, profile$ES,
        format_pval(profile$pval), format_pval(profile$padj),
        profile$n_leading_edge, profile$size
      ))

      file_prefix <- file.path(
        out_dir,
        sprintf("%s_%s_GSEA_%s_%s_predictor_%s",
                sanitize_token(ds_id), sanitize_token(stratum),
                sanitize_token(coll_label), sanitize_token(gs_name),
                sanitize_token(subunit))
      )

      # Save source data files for this targeted GSEA
      data.table::fwrite(profile$curve_data_full, paste0(file_prefix, "_curve_data.csv"))
      data.table::fwrite(profile$members_df,      paste0(file_prefix, "_geneset_members.csv"))

      # Export individual GSEA plots (with and without stats annotation)
      if (EXPORT_INDIVIDUAL_WITH_STATS) {
        p_single_stats <- build_single_gsea_plot(profile, show_stats = TRUE)
        save_pdf_and_tiff(
          plot_obj = p_single_stats,
          out_base = paste0(file_prefix, "_with_stats"),
          width    = SINGLE_PLOT_WIDTH,
          height   = SINGLE_PLOT_HEIGHT,
          dpi      = OUT_DPI
        )
      }
      if (EXPORT_INDIVIDUAL_NO_STATS) {
        p_single_clean <- build_single_gsea_plot(profile, show_stats = FALSE)
        save_pdf_and_tiff(
          plot_obj = p_single_clean,
          out_base = paste0(file_prefix, "_no_stats"),
          width    = SINGLE_PLOT_WIDTH,
          height   = SINGLE_PLOT_HEIGHT,
          dpi      = OUT_DPI
        )
      }

      prof_key <- paste(stratum, ds_id, coll_label, gs_name, subunit, sep = "|")
      all_profiles[[prof_key]] <- profile
      summary_rows[[prof_key]] <- profile_to_summary_row(profile)
    }
  }
}

# ==============================================================================
# Section 8: Multi-Predictor and Multi-Gene-Set Overlay Comparison Plots
# ==============================================================================

if (length(all_profiles) > 0L) {
  summary_df <- as.data.frame(data.table::rbindlist(summary_rows, use.names = TRUE, fill = TRUE))

  # ---- 8a. Multi-predictor overlay per (stratum, dataset, collection, pathway)
  if (EXPORT_MULTI_PREDICTOR_OVERLAY) {
    grp_df <- unique(summary_df[, c("stratum", "dataset", "collection", "pathway"), drop = FALSE])
    for (g in seq_len(nrow(grp_df))) {
      st <- grp_df$stratum[g]
      ds <- grp_df$dataset[g]
      cl <- grp_df$collection[g]
      pw <- grp_df$pathway[g]

      sub_profs <- Filter(
        function(pr) {
          identical(pr$stratum, st) && identical(pr$dataset, ds) &&
            identical(pr$collection, cl) && identical(pr$pathway, pw)
        },
        all_profiles
      )
      if (length(sub_profs) < 2L) next

      preds_present <- vapply(sub_profs, function(pr) pr$predictor, character(1))
      pred_tag <- if (length(preds_present) <= 4L) {
        paste(sanitize_token(preds_present), collapse = "_vs_")
      } else {
        sprintf("%d_predictors", length(preds_present))
      }

      message(sprintf("\n[Overlay: Predictors] %s | %s | %s | %s (%s)",
                      ds, st, cl, pw, paste(preds_present, collapse = " vs ")))

      ov <- build_overlay_gsea_plot(
        profile_list = sub_profs,
        mode         = "predictors",
        stratum      = st,
        dataset      = ds,
        coll_label   = cl,
        fixed_name   = pw
      )
      if (!is.null(ov)) {
        out_dir <- file.path(OUT_ROOT, st, ds)
        dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
        ov_base <- file.path(
          out_dir,
          sprintf("%s_%s_GSEA_%s_%s_overlay_%s",
                  sanitize_token(ds), sanitize_token(st),
                  sanitize_token(cl), sanitize_token(pw), pred_tag)
        )
        save_pdf_and_tiff(
          plot_obj = ov$plot,
          out_base = ov_base,
          width    = ov$width,
          height   = ov$height,
          dpi      = OUT_DPI
        )

        ov_summary <- as.data.frame(data.table::rbindlist(
          lapply(sub_profs, profile_to_summary_row),
          use.names = TRUE, fill = TRUE
        ))
        data.table::fwrite(ov_summary, paste0(ov_base, "_summary.csv"))

        le_comp <- build_leading_edge_comparison_table(sub_profs)
        if (!is.null(le_comp)) {
          data.table::fwrite(le_comp, paste0(ov_base, "_leading_edge_comparison.csv"))
        }
      }
    }
  }

  # ---- 8b. Multi-gene-set overlay per (stratum, dataset, collection, predictor)
  if (EXPORT_MULTI_GENESET_OVERLAY) {
    grp_df <- unique(summary_df[, c("stratum", "dataset", "collection", "csn_subunit"), drop = FALSE])
    for (g in seq_len(nrow(grp_df))) {
      st   <- grp_df$stratum[g]
      ds   <- grp_df$dataset[g]
      cl   <- grp_df$collection[g]
      pred <- grp_df$csn_subunit[g]

      sub_profs <- Filter(
        function(pr) {
          identical(pr$stratum, st) && identical(pr$dataset, ds) &&
            identical(pr$collection, cl) && identical(pr$predictor, pred)
        },
        all_profiles
      )
      if (length(sub_profs) < 2L) next

      pws_present <- vapply(sub_profs, function(pr) pr$pathway, character(1))
      gs_tag <- sprintf("%d_genesets", length(pws_present))

      message(sprintf("\n[Overlay: Gene Sets] %s | %s | %s | %s (%d gene sets)",
                      ds, st, cl, pred, length(pws_present)))

      ov <- build_overlay_gsea_plot(
        profile_list = sub_profs,
        mode         = "genesets",
        stratum      = st,
        dataset      = ds,
        coll_label   = cl,
        fixed_name   = pred
      )
      if (!is.null(ov)) {
        out_dir <- file.path(OUT_ROOT, st, ds)
        dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
        ov_base <- file.path(
          out_dir,
          sprintf("%s_%s_GSEA_%s_predictor_%s_overlay_%s",
                  sanitize_token(ds), sanitize_token(st),
                  sanitize_token(cl), sanitize_token(pred), gs_tag)
        )
        save_pdf_and_tiff(
          plot_obj = ov$plot,
          out_base = ov_base,
          width    = ov$width,
          height   = ov$height,
          dpi      = OUT_DPI
        )

        ov_summary <- as.data.frame(data.table::rbindlist(
          lapply(sub_profs, profile_to_summary_row),
          use.names = TRUE, fill = TRUE
        ))
        data.table::fwrite(ov_summary, paste0(ov_base, "_summary.csv"))
      }
    }
  }

  # ---- 8c. Save grand targeted GSEA summary CSV ------------------------------
  grand_file <- file.path(OUT_ROOT, "ALL_selected_GSEA_results.csv")
  data.table::fwrite(summary_df, grand_file)
  message(sprintf("\nGrand targeted GSEA summary saved: %s", grand_file))

  message("\n========== Targeted GSEA Summary ==========")
  print_cols <- intersect(
    c("dataset", "stratum", "csn_subunit", "collection", "pathway",
      "size", "n_leading_edge", "ES", "NES", "pval", "padj"),
    names(summary_df)
  )
  print(summary_df[, print_cols, drop = FALSE], row.names = FALSE)
} else {
  message("\nNo targeted GSEA results or plots were generated. Check warnings above.")
}

# ==============================================================================
# Section 9: Reproducibility Record
# ==============================================================================

session_file <- file.path(OUT_ROOT, "sessionInfo.txt")
writeLines(
  c(
    paste("Run date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste("Project root:", BASE_DIR),
    paste("DEG input directory:", DEG_ROOT),
    paste("Output directory:", OUT_ROOT),
    paste("Selected strata:", if (is.null(STRATA_TO_RUN)) "ALL" else paste(STRATA_TO_RUN, collapse = ", ")),
    paste("Selected datasets:", if (is.null(DATASETS_TO_RUN)) "ALL" else paste(DATASETS_TO_RUN, collapse = ", ")),
    paste("Selected predictors:", if (is.null(PREDICTORS_TO_RUN)) "ALL" else paste(PREDICTORS_TO_RUN, collapse = ", ")),
    sprintf(
      "Parameters: scoreType=std | gseaParam=%g | minSize=%d | maxSize=%d | nPermSimple=%d | eps=%g | seed=%d | fullCollectionFDR=%s | BPPARAM=SerialParam",
      GSEA_PARAM, GSEA_MIN_SIZE, GSEA_MAX_SIZE, GSEA_NPERM, GSEA_EPS, GSEA_SEED,
      as.character(COMPUTE_COLLECTION_WIDE_FDR)
    ),
    sprintf(
      "Graphics: PDF (vector) + TIFF (%d DPI, LZW via %s) | Individual variants: with_stats=%s, no_stats=%s",
      OUT_DPI, ifelse(HAS_RAGG, "ragg::agg_tiff", "grDevices::tiff"),
      as.character(EXPORT_INDIVIDUAL_WITH_STATS), as.character(EXPORT_INDIVIDUAL_NO_STATS)
    ),
    "MSigDB targets:",
    paste0("  ", collection_meta),
    "",
    utils::capture.output(utils::sessionInfo())
  ),
  session_file
)

message("\n============================================================")
message("  Targeted GSEA analysis and publication plots completed!")
message(sprintf("  Output directory: %s", OUT_ROOT))
message("============================================================\n")
