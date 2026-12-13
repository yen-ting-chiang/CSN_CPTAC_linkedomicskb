################################################################################
# CSN Subunits Protein Abundance Pan-Cancer Meta-DEG Preranked GSEA (fgsea)
#
# Description:
#   For each TP53 stratum and CSN predictor, perform preranked Gene Set
#   Enrichment Analysis (GSEA) against MSigDB collections using the pan-cancer
#   Liptak-Stouffer meta Z-scores from
#   CSN_subunits_protein_abundance_limma_DEG_meta.R.
#
# Methodological Specifications:
#   1. Ranking metric:
#      Pan-cancer sample-size-weighted Liptak-Stouffer `meta_Z_score`, which
#      integrates both effect direction and cross-cohort statistical evidence.
#      Rows flagged `is_predictor == TRUE` and unmapped Ensembl IDs are
#      excluded prior to ranking.
#   2. Outcome-independent deduplication:
#      When multiple Ensembl IDs map to the same HGNC symbol, the representative
#      record is selected by highest cross-cohort coverage (`n_datasets`, then
#      `total_samples`, then deterministic `ensembl_id_base`) rather than
#      maximum |meta_Z_score|, preventing selection bias.
#   3. Deterministic multilevel GSEA (fgsea):
#      Runs fgsea::fgsea() with scoreType = "std", nPermSimple = 10000,
#      eps = 0, and deterministic serial BiocParallel RNG seeding
#      (SerialParam(RNGseed = GSEA_SEED)).
#   4. MSigDB compatibility:
#      Supports both msigdbr >= 10.0.0 (`collection` / `subcollection`) and
#      msigdbr < 10.0.0 (`category` / `subcategory`).
#
# References:
#   - Korotkevich G et al. (2021) bioRxiv doi:10.1101/060012.
#   - Subramanian A et al. (2005) PNAS 102(43):15545-15550.
#   - Willer CJ, Li Y, Abecasis GR (2010) Bioinformatics 26(17):2190-2191.
################################################################################

# ==============================================================================
# Section 0: Package Verification and Loading
# ==============================================================================

required_cran <- c("data.table", "dplyr", "msigdbr")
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

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(msigdbr)
  library(fgsea)
  library(BiocParallel)
})

# ==============================================================================
# Section 1: Portable Path Resolution and Global Configuration
# ==============================================================================

#' Resolve project root directory portably across macOS, Windows, and Linux
resolve_base_path <- function() {
  is_project_root <- function(dir_path) {
    dir.exists(file.path(dir_path, "CSN_subunits_protein_abundance_limma_DEG_meta")) ||
      file.exists(file.path(dir_path, "CSN_CPTAC_linkedomicskb.Rproj")) ||
      file.exists(file.path(
        dir_path, "BRCA",
        "BRCA_proteomics_gene_abundance_log2_reference_intensity_normalized_Tumor.txt"
      ))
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

BASE_DIR      <- resolve_base_path()
DEG_META_ROOT <- file.path(BASE_DIR, "CSN_subunits_protein_abundance_limma_DEG_meta")
OUT_ROOT      <- file.path(BASE_DIR, "CSN_subunits_protein_abundance_limma_DEG_meta_GSEA")
dir.create(OUT_ROOT, showWarnings = FALSE, recursive = TRUE)

# ---- 1a. User-configurable subset filters ------------------------------------
STRATA_TO_RUN   <- NULL
SUBUNITS_TO_RUN <- NULL

# ---- 1b. User-configurable MSigDB collections --------------------------------
MSIGDB_COLLECTIONS <- list(
  list(collection = "H", subcollection = NULL, label = "Hallmark")
)

# ---- 1c. GSEA parameters -----------------------------------------------------
GSEA_MIN_SIZE <- 15L
GSEA_MAX_SIZE <- 500L
GSEA_NPERM    <- 10000L
GSEA_SEED     <- 42L
GSEA_EPS      <- 0

# ==============================================================================
# Section 2: Discover Meta-DEG Result Files
# ==============================================================================

message("\n============================================================")
message("  CSN Subunits Protein Abundance Meta-DEG Preranked GSEA")
message("  Project root   : ", BASE_DIR)
message("  Meta-DEG input : ", DEG_META_ROOT)
message("  Output dir     : ", OUT_ROOT)
message("  Ranking metric : pan-cancer Liptak-Stouffer meta_Z_score")
message("  Database       : MSigDB via msigdbr ", as.character(utils::packageVersion("msigdbr")))
message("============================================================\n")

deg_files <- list.files(
  DEG_META_ROOT,
  pattern    = "_meta_limma_DEG_predictor_.*\\.csv$",
  recursive  = TRUE,
  full.names = TRUE
)
deg_files <- deg_files[!grepl("^ALL_strata_", basename(deg_files))]

if (length(deg_files) == 0L) {
  stop(
    "No Meta-DEG result files found in: ", DEG_META_ROOT,
    "\nPlease run CSN_subunits_protein_abundance_limma_DEG_meta.R first.",
    call. = FALSE
  )
}

message(sprintf("[Discovery] Found %d per-predictor Meta-DEG result files", length(deg_files)))

parse_deg_path <- function(filepath) {
  fname <- tools::file_path_sans_ext(basename(filepath))
  m <- regmatches(
    fname,
    regexec("^(.+?)_meta_limma_DEG_predictor_(.+)$", fname, perl = TRUE)
  )[[1]]
  if (length(m) == 3L) {
    return(data.frame(
      filepath = filepath,
      stratum  = m[2],
      subunit  = m[3],
      stringsAsFactors = FALSE
    ))
  }
  NULL
}

file_info_list <- Filter(Negate(is.null), lapply(deg_files, parse_deg_path))
if (length(file_info_list) == 0L) {
  stop("No Meta-DEG filenames matched {STRATUM}_meta_limma_DEG_predictor_{SUBUNIT}.csv.",
       call. = FALSE)
}
file_info <- as.data.frame(data.table::rbindlist(file_info_list, use.names = TRUE))
file_info <- file_info[order(file_info$stratum, file_info$subunit), ]
rownames(file_info) <- NULL

message(sprintf("[Discovery] Parsed %d valid Meta-DEG files across:", nrow(file_info)))
message(sprintf("  Strata  : %s", paste(sort(unique(file_info$stratum)), collapse = ", ")))
message(sprintf("  Subunits: %s", paste(sort(unique(file_info$subunit)), collapse = ", ")))

if (!is.null(STRATA_TO_RUN)) {
  file_info <- file_info[file_info$stratum %in% STRATA_TO_RUN, , drop = FALSE]
  message(sprintf("[Filter] Strata restricted to: %s", paste(STRATA_TO_RUN, collapse = ", ")))
}
if (!is.null(SUBUNITS_TO_RUN)) {
  file_info <- file_info[file_info$subunit %in% SUBUNITS_TO_RUN, , drop = FALSE]
  message(sprintf("[Filter] Subunits restricted to: %s", paste(SUBUNITS_TO_RUN, collapse = ", ")))
}

if (nrow(file_info) == 0L) {
  stop("No Meta-DEG files remain after applying user filters.", call. = FALSE)
}

# ==============================================================================
# Section 3: Retrieve MSigDB Gene Sets (msigdbr v7.x and v10.x Compatible)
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

message("\n[MSigDB] Retrieving gene sets ...")
all_gene_sets   <- list()
collection_meta <- character(0)

for (coll in MSIGDB_COLLECTIONS) {
  cat_label    <- coll$label
  coll_code    <- if (!is.null(coll$collection)) coll$collection else coll$category
  subcoll_code <- if (!is.null(coll$subcollection)) coll$subcollection else coll$subcategory

  message(sprintf("  Fetching collection: %s (collection = %s, subcollection = %s)",
                  cat_label, coll_code,
                  ifelse(is.null(subcoll_code), "ALL", subcoll_code)))

  msig_df <- fetch_msigdbr_collection(coll_code, subcoll_code)
  if (nrow(msig_df) == 0L) {
    warning(sprintf("No gene sets retrieved for collection '%s'. Skipping.", cat_label))
    next
  }

  gs_list <- lapply(split(msig_df$gene_symbol, msig_df$gs_name), unique)
  msg_line <- sprintf("  Collection '%s': %d gene sets, %d unique HGNC symbols",
                      cat_label, length(gs_list), length(unique(msig_df$gene_symbol)))
  message(msg_line)

  all_gene_sets[[cat_label]] <- gs_list
  collection_meta <- c(collection_meta, trimws(msg_line))
}

if (length(all_gene_sets) == 0L) {
  stop("No MSigDB gene sets were retrieved. Check MSIGDB_COLLECTIONS.", call. = FALSE)
}

# ==============================================================================
# Section 4: Preranked GSEA Worker Function
# ==============================================================================

run_fgsea_one <- function(deg_filepath, stratum, subunit,
                          gs_list, coll_label,
                          min_size = GSEA_MIN_SIZE,
                          max_size = GSEA_MAX_SIZE,
                          n_perm   = GSEA_NPERM,
                          seed     = GSEA_SEED,
                          eps      = GSEA_EPS) {

  deg_df <- data.table::fread(deg_filepath, header = TRUE)

  if ("is_predictor" %in% names(deg_df)) {
    deg_df <- deg_df[is.na(deg_df$is_predictor) | !as.logical(deg_df$is_predictor), ]
  }

  if (!all(c("gene_symbol", "meta_Z_score") %in% names(deg_df))) {
    warning(sprintf("[%s|%s] Missing 'gene_symbol' or 'meta_Z_score'. Skip.",
                    stratum, subunit))
    return(NULL)
  }

  deg_df <- deg_df[
    !is.na(deg_df$gene_symbol) &
      nzchar(trimws(deg_df$gene_symbol)) &
      !grepl("^ENSG", deg_df$gene_symbol) &
      is.finite(deg_df$meta_Z_score),
  ]

  if (nrow(deg_df) == 0L) return(NULL)

  # Outcome-independent deduplication of duplicate HGNC symbols:
  # Prefer highest cohort coverage (`n_datasets`), then `total_samples`, then `ensembl_id_base`.
  if (anyDuplicated(deg_df$gene_symbol)) {
    ord_ds  <- if ("n_datasets" %in% names(deg_df))    -as.numeric(deg_df$n_datasets)    else rep(0, nrow(deg_df))
    ord_tot <- if ("total_samples" %in% names(deg_df)) -as.numeric(deg_df$total_samples) else rep(0, nrow(deg_df))
    ord_id  <- if ("ensembl_id_base" %in% names(deg_df)) as.character(deg_df$ensembl_id_base) else seq_len(nrow(deg_df))
    ord_ds[!is.finite(ord_ds)]   <- Inf
    ord_tot[!is.finite(ord_tot)] <- Inf
    deg_df <- deg_df[order(ord_ds, ord_tot, ord_id), ]
    deg_df <- deg_df[!duplicated(deg_df$gene_symbol), ]
  }

  if (nrow(deg_df) < 50L) {
    warning(sprintf("[%s|%s] Only %d genes after filtering (need >= 50). Skip.",
                    stratum, subunit, nrow(deg_df)))
    return(NULL)
  }

  ranks <- setNames(as.numeric(deg_df$meta_Z_score), as.character(deg_df$gene_symbol))
  ranks <- sort(ranks, decreasing = TRUE)

  n_ties <- sum(duplicated(ranks))
  if (n_ties > 0L) {
    message(sprintf("  [Note] %d exact tie(s) in meta_Z_score (%.2f%%)",
                    n_ties, 100 * n_ties / length(ranks)))
  }

  set.seed(seed)
  bpparam_serial <- BiocParallel::SerialParam(RNGseed = as.integer(seed))
  fgsea_res <- fgsea::fgsea(
    pathways    = gs_list,
    stats       = ranks,
    scoreType   = "std",
    minSize     = min_size,
    maxSize     = max_size,
    nPermSimple = n_perm,
    eps         = eps,
    BPPARAM     = bpparam_serial
  )

  if (is.null(fgsea_res) || nrow(fgsea_res) == 0L) return(NULL)

  n_na_p <- sum(!is.finite(fgsea_res$pval))
  if (n_na_p > 0L) {
    message(sprintf("  [Warning] %d pathway(s) returned non-finite p-value from fgseaMultilevel",
                    n_na_p))
  }

  fgsea_res$leadingEdge <- vapply(
    fgsea_res$leadingEdge,
    function(x) paste(x, collapse = ";"),
    character(1)
  )

  fgsea_res$stratum        <- stratum
  fgsea_res$csn_subunit    <- subunit
  fgsea_res$collection     <- coll_label
  fgsea_res$n_ranked_genes <- length(ranks)

  col_order <- c(
    "stratum", "csn_subunit", "collection", "n_ranked_genes",
    "pathway", "pval", "padj", "log2err", "ES", "NES", "size", "leadingEdge"
  )
  col_order <- col_order[col_order %in% names(fgsea_res)]
  fgsea_res <- fgsea_res[, ..col_order]
  fgsea_res <- fgsea_res[order(-fgsea_res$NES), ]

  as.data.frame(fgsea_res)
}

# ==============================================================================
# Section 5: Run Meta-DEG Preranked GSEA Across All Combinations
# ==============================================================================

message("\n============================================================")
message("  Running Meta-DEG Preranked GSEA (deterministic SerialParam)")
message(sprintf("  MSigDB collections   : %s", paste(names(all_gene_sets), collapse = ", ")))
message(sprintf("  Gene set size filter : [%d, %d]", GSEA_MIN_SIZE, GSEA_MAX_SIZE))
message(sprintf("  nPermSimple = %d | eps = %g | Seed = %d", GSEA_NPERM, GSEA_EPS, GSEA_SEED))
message("============================================================\n")

all_gsea_results <- list()
total_jobs  <- nrow(file_info) * length(all_gene_sets)
job_counter <- 0L

for (i in seq_len(nrow(file_info))) {
  fi       <- file_info[i, ]
  stratum  <- fi$stratum
  subunit  <- fi$subunit
  deg_file <- fi$filepath

  for (coll_label in names(all_gene_sets)) {
    job_counter <- job_counter + 1L
    gs_list <- all_gene_sets[[coll_label]]

    message(sprintf("[%d/%d] %s | %s | Collection: %s",
                    job_counter, total_jobs, stratum, subunit, coll_label))

    res <- tryCatch(
      run_fgsea_one(
        deg_filepath = deg_file,
        stratum      = stratum,
        subunit      = subunit,
        gs_list      = gs_list,
        coll_label   = coll_label
      ),
      error = function(e) {
        message(sprintf("  ERROR: %s", conditionMessage(e)))
        NULL
      }
    )

    if (!is.null(res) && nrow(res) > 0L) {
      n_sig_005 <- sum(res$padj < 0.05, na.rm = TRUE)
      n_sig_025 <- sum(res$padj < 0.25, na.rm = TRUE)
      message(sprintf("  Results: %d pathways | FDR < 0.05: %d | FDR < 0.25: %d",
                      nrow(res), n_sig_005, n_sig_025))

      out_dir <- file.path(OUT_ROOT, stratum)
      dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

      out_file <- file.path(
        out_dir,
        paste0(stratum, "_meta_GSEA_", coll_label, "_predictor_", subunit, ".csv")
      )
      data.table::fwrite(res, out_file)

      key <- paste(stratum, subunit, coll_label, sep = "|")
      all_gsea_results[[key]] <- res
    } else {
      message("  No results (skipped or empty)")
    }
  }
}

# ==============================================================================
# Section 6: Combined Outputs and Summary Tables
# ==============================================================================

if (length(all_gsea_results) > 0L) {
  grand_combined <- data.table::rbindlist(all_gsea_results, use.names = TRUE, fill = TRUE)

  strata_present <- unique(grand_combined$stratum)
  colls_present  <- unique(grand_combined$collection)

  for (st in strata_present) {
    st_data <- grand_combined[stratum == st]
    if (nrow(st_data) == 0L) next
    st_dir <- file.path(OUT_ROOT, st)
    dir.create(st_dir, showWarnings = FALSE, recursive = TRUE)

    for (cl in colls_present) {
      cl_data <- st_data[collection == cl]
      if (nrow(cl_data) == 0L) next
      data.table::fwrite(
        cl_data,
        file.path(st_dir, paste0(st, "_meta_GSEA_", cl, "_all_CSN_subunits.csv"))
      )
    }

    data.table::fwrite(
      st_data,
      file.path(st_dir, paste0(st, "_meta_GSEA_all_collections_all_CSN_subunits.csv"))
    )
  }

  grand_file <- file.path(OUT_ROOT, "ALL_strata_meta_GSEA_all_collections_all_CSN_subunits.csv")
  data.table::fwrite(grand_combined, grand_file)
  message(sprintf("\nGrand combined CSV saved: %s", grand_file))

  summary_df <- as.data.frame(grand_combined) %>%
    dplyr::group_by(stratum, csn_subunit, collection) %>%
    dplyr::summarise(
      n_ranked_genes    = dplyr::first(n_ranked_genes),
      n_pathways_tested = sum(is.finite(pval)),
      n_sig_FDR_0.05    = sum(padj < 0.05, na.rm = TRUE),
      n_sig_FDR_0.10    = sum(padj < 0.10, na.rm = TRUE),
      n_sig_FDR_0.25    = sum(padj < 0.25, na.rm = TRUE),
      n_up_FDR_0.05     = sum(padj < 0.05 & NES > 0, na.rm = TRUE),
      n_down_FDR_0.05   = sum(padj < 0.05 & NES < 0, na.rm = TRUE),
      n_up_FDR_0.25     = sum(padj < 0.25 & NES > 0, na.rm = TRUE),
      n_down_FDR_0.25   = sum(padj < 0.25 & NES < 0, na.rm = TRUE),
      top_pathway       = if (any(is.finite(pval))) pathway[which.min(pval)] else NA_character_,
      top_pathway_NES   = if (any(is.finite(pval))) NES[which.min(pval)]     else NA_real_,
      top_pathway_padj  = if (any(is.finite(pval))) padj[which.min(pval)]    else NA_real_,
      .groups = "drop"
    )

  summary_file <- file.path(OUT_ROOT, "ALL_strata_meta_GSEA_summary.csv")
  data.table::fwrite(summary_df, summary_file)
  message(sprintf("Summary CSV saved: %s", summary_file))

  for (st in strata_present) {
    st_summary <- summary_df[summary_df$stratum == st, , drop = FALSE]
    if (nrow(st_summary) == 0L) next
    data.table::fwrite(
      st_summary,
      file.path(OUT_ROOT, st, paste0(st, "_meta_GSEA_summary.csv"))
    )
  }

  message("\n========== Meta-DEG GSEA Summary ==========")
  print(as.data.frame(summary_df), row.names = FALSE)
} else {
  message("\nNo Meta-DEG GSEA results were generated.")
}

# ==============================================================================
# Section 7: Reproducibility Record
# ==============================================================================

session_file <- file.path(OUT_ROOT, "sessionInfo.txt")
writeLines(
  c(
    paste("Run date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste("Project root:", BASE_DIR),
    paste("Meta-DEG input directory:", DEG_META_ROOT),
    paste("Output directory:", OUT_ROOT),
    sprintf(
      "Parameters: scoreType=std | minSize=%d | maxSize=%d | nPermSimple=%d | eps=%g | seed=%d | BPPARAM=SerialParam",
      GSEA_MIN_SIZE, GSEA_MAX_SIZE, GSEA_NPERM, GSEA_EPS, GSEA_SEED
    ),
    "MSigDB collections:",
    paste0("  ", collection_meta),
    "",
    utils::capture.output(utils::sessionInfo())
  ),
  session_file
)

message("\n============================================================")
message("  All Meta-DEG GSEA analyses completed!")
message(sprintf("  Output directory: %s", OUT_ROOT))
message("============================================================\n")
