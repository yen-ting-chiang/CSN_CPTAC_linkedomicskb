################################################################################
# CSN Subunits Phosphoprotein Abundance Gene-Level GSEA Pan-Cancer Meta-Analysis
# (Liptak-Stouffer)
#
# Description:
#   Combine per-cohort gene-level phosphoproteome GSEA results (from
#   CSN_subunits_phosphoprotein_abundance_gene_level_GSEA.R) across CPTAC
#   cohorts for each TP53 stratum, CSN predictor, and MSigDB collection using
#   the sample-size-weighted Liptak-Stouffer Z-score method with
#   Benjamini-Hochberg FDR adjustment.
#
# Methodological Specifications:
#   1. Signed Z-score transformation:
#      For each pathway in cohort k:
#        z_k = sign(NES_k) * qnorm(pval_k / 2, lower.tail = FALSE),
#      with pval_k floored at .Machine$double.xmin to prevent infinite Z-scores.
#   2. Sample-size weighting (Willer et al., 2010, Bioinformatics):
#      Uses sqrt(n_samples) weights propagated from limma_DPS.R ->
#      gene_level_GSEA.R (falling back to unweighted w = 1 only if `n_samples`
#      is absent/NA, and explicitly recording `weight_method`).
#   3. Inclusion threshold & FDR control:
#      Requires presence in at least MIN_DATASETS >= 3 cohorts per pathway.
#      Benjamini-Hochberg FDR (`meta_BH_FDR`) is computed across all tested
#      pathways within each (stratum, predictor, collection).
#
# References:
#   - Willer CJ, Li Y, Abecasis GR (2010) Bioinformatics 26(17):2190-2191.
#   - Benjamini Y, Hochberg Y (1995) J R Stat Soc Ser B 57:289-300.
################################################################################

# ==============================================================================
# Section 0: Package Verification and Loading
# ==============================================================================

required_cran <- c("data.table", "dplyr")
missing_cran  <- required_cran[!vapply(required_cran, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_cran) > 0L) {
  stop(
    "Missing required CRAN package(s). Install via: install.packages(c(",
    paste(sprintf('"%s"', missing_cran), collapse = ", "), "))",
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
})

# ==============================================================================
# Section 1: Portable Path Resolution and Global Configuration
# ==============================================================================

#' Resolve project root directory portably across macOS, Windows, and Linux
resolve_base_path <- function() {
  is_project_root <- function(dir_path) {
    dir.exists(file.path(dir_path, "CSN_subunits_phosphoprotein_abundance_gene_level_GSEA")) ||
      file.exists(file.path(dir_path, "CSN_CPTAC_linkedomicskb.Rproj")) ||
      file.exists(file.path(
        dir_path, "BRCA",
        "BRCA_phospho_site_abundance_log2_reference_intensity_normalized_Tumor.txt"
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

BASE_DIR  <- resolve_base_path()
INPUT_DIR <- file.path(BASE_DIR, "CSN_subunits_phosphoprotein_abundance_gene_level_GSEA")
OUT_ROOT  <- file.path(BASE_DIR, "CSN_subunits_phosphoprotein_abundance_gene_level_GSEA_meta")

# Minimum number of cohorts required for meta-analysis of a pathway
MIN_DATASETS <- 3L

dir.create(OUT_ROOT, showWarnings = FALSE, recursive = TRUE)

# ==============================================================================
# Section 2: Load Per-Cohort Gene-Level GSEA Input Files
# ==============================================================================

message("\n============================================================")
message("  CSN Subunits Phospho Gene-Level GSEA Pan-Cancer Meta-Analysis")
message("  Project root : ", BASE_DIR)
message("  Input dir    : ", INPUT_DIR)
message("  Output dir   : ", OUT_ROOT)
message("  MIN_DATASETS : ", MIN_DATASETS)
message("============================================================\n")

grand_file <- file.path(
  INPUT_DIR,
  "ALL_datasets_ALL_strata_gene_level_GSEA_all_collections_all_CSN_subunits.csv"
)

if (file.exists(grand_file)) {
  message("Loading grand combined gene-level GSEA file: ", basename(grand_file))
  full_dt <- data.table::fread(grand_file)
} else {
  message("Grand combined file not found; scanning per-cohort gene-level GSEA CSVs ...")
  all_files <- list.files(
    INPUT_DIR,
    pattern    = "_gene_level_GSEA_.*_predictor_.*\\.csv$",
    recursive  = TRUE,
    full.names = TRUE
  )
  all_files <- all_files[!grepl("^ALL_datasets_", basename(all_files))]
  if (length(all_files) == 0L) {
    stop(
      "No gene-level GSEA result files found in: ", INPUT_DIR,
      "\nPlease run CSN_subunits_phosphoprotein_abundance_gene_level_GSEA.R first.",
      call. = FALSE
    )
  }
  message(sprintf("Found %d per-cohort gene-level GSEA files. Loading ...", length(all_files)))
  full_dt <- data.table::rbindlist(lapply(all_files, data.table::fread), use.names = TRUE, fill = TRUE)
}

req_cols <- c("dataset", "stratum", "csn_subunit", "collection", "pathway", "NES", "pval", "size")
missing_cols <- setdiff(req_cols, names(full_dt))
if (length(missing_cols) > 0L) {
  stop("Missing required column(s) in gene-level GSEA input: ",
       paste(missing_cols, collapse = ", "), call. = FALSE)
}

has_n_samples <- ("n_samples" %in% names(full_dt)) && any(is.finite(full_dt$n_samples) & full_dt$n_samples > 0)
message(sprintf(
  "Weighting mode: %s",
  if (has_n_samples) "Sample-size-weighted Liptak-Stouffer (w = sqrt(n_samples))"
  else "Unweighted Stouffer (w = 1; 'n_samples' column unavailable)"
))

full_dt <- full_dt[is.finite(pval) & is.finite(NES)]

min_p <- .Machine$double.xmin
full_dt[pval < min_p, pval := min_p]
full_dt[pval > 1,     pval := 1]

# ==============================================================================
# Section 3: Liptak-Stouffer GSEA Meta-Analysis Function
# ==============================================================================

run_stouffer_meta_gsea <- function(df) {
  if (anyDuplicated(df$dataset)) {
    df <- df[!duplicated(df$dataset)]
  }
  df <- df[order(df$dataset)]

  z_scores <- sign(df$NES) * stats::qnorm(df$pval / 2, lower.tail = FALSE)

  use_weighted <- ("n_samples" %in% names(df)) &&
    all(is.finite(df$n_samples) & df$n_samples > 0)

  if (use_weighted) {
    w          <- sqrt(df$n_samples)
    total_n    <- as.integer(sum(df$n_samples))
    w_mean_nes <- sum(df$n_samples * df$NES) / sum(df$n_samples)
    w_method   <- "sqrt_n"
  } else {
    w          <- rep(1, nrow(df))
    total_n    <- NA_integer_
    w_mean_nes <- mean(df$NES)
    w_method   <- "unweighted"
  }

  z_meta <- sum(w * z_scores) / sqrt(sum(w^2))
  p_meta <- 2 * stats::pnorm(abs(z_meta), lower.tail = FALSE)

  up_idx   <- which(df$NES > 0 & df$pval < 0.05)
  down_idx <- which(df$NES < 0 & df$pval < 0.05)

  has_padj     <- "padj" %in% names(df)
  n_up_fdr05   <- if (has_padj) sum(df$NES > 0 & is.finite(df$padj) & df$padj < 0.05) else NA_integer_
  n_down_fdr05 <- if (has_padj) sum(df$NES < 0 & is.finite(df$padj) & df$padj < 0.05) else NA_integer_

  list(
    meta_Z_score          = z_meta,
    meta_p_value          = p_meta,
    mean_NES              = mean(df$NES),
    weighted_mean_NES     = w_mean_nes,
    sd_NES                = if (nrow(df) > 1L) stats::sd(df$NES) else NA_real_,
    mean_size             = round(mean(df$size)),
    n_datasets            = as.integer(nrow(df)),
    total_samples         = total_n,
    weight_method         = w_method,
    datasets              = paste(df$dataset, collapse = "|"),
    n_up_sig_datasets     = as.integer(length(up_idx)),
    up_sig_datasets       = if (length(up_idx) > 0L) paste(df$dataset[up_idx], collapse = "|") else "",
    n_down_sig_datasets   = as.integer(length(down_idx)),
    down_sig_datasets     = if (length(down_idx) > 0L) paste(df$dataset[down_idx], collapse = "|") else "",
    n_up_fdr05_datasets   = as.integer(n_up_fdr05),
    n_down_fdr05_datasets = as.integer(n_down_fdr05)
  )
}

# ==============================================================================
# Section 4: Execute Meta-Analysis per Stratum, Predictor, and Collection
# ==============================================================================

strata <- sort(unique(full_dt$stratum))
summary_records <- list()

for (strat in strata) {
  strat_dt    <- full_dt[stratum == strat]
  predictors  <- unique(strat_dt$csn_subunit)
  collections <- unique(strat_dt$collection)

  strat_out_dir <- file.path(OUT_ROOT, strat)
  dir.create(strat_out_dir, recursive = TRUE, showWarnings = FALSE)

  for (pred in predictors) {
    for (coll in collections) {
      message(sprintf("Processing Stratum: %s | Predictor: %s | Collection: %s",
                      strat, pred, coll))

      pred_coll_dt <- strat_dt[csn_subunit == pred & collection == coll]
      if (nrow(pred_coll_dt) == 0L) next

      pred_coll_dt <- unique(pred_coll_dt, by = c("pathway", "dataset"))

      meta_res <- pred_coll_dt[, run_stouffer_meta_gsea(.SD), by = .(pathway)]
      meta_res <- meta_res[n_datasets >= MIN_DATASETS]

      if (nrow(meta_res) == 0L) {
        message(sprintf("  No pathways passed MIN_DATASETS >= %d. Skipping.", MIN_DATASETS))
        next
      }

      wide_dt <- data.table::dcast(
        pred_coll_dt[pathway %in% meta_res$pathway],
        pathway ~ dataset,
        value.var = c("NES", "pval")
      )

      meta_res <- merge(meta_res, wide_dt, by = "pathway", all.x = TRUE)
      meta_res[, meta_BH_FDR := stats::p.adjust(meta_p_value, method = "BH")]
      meta_res[, csn_subunit := pred]
      meta_res[, collection  := coll]
      meta_res[, stratum     := strat]

      fixed_cols <- c(
        "pathway",
        "n_up_sig_datasets", "up_sig_datasets",
        "n_down_sig_datasets", "down_sig_datasets",
        "n_up_fdr05_datasets", "n_down_fdr05_datasets",
        "stratum", "collection", "csn_subunit",
        "meta_p_value", "meta_BH_FDR", "meta_Z_score",
        "mean_NES", "weighted_mean_NES", "sd_NES", "mean_size",
        "n_datasets", "total_samples", "weight_method", "datasets"
      )
      other_cols <- sort(setdiff(names(meta_res), fixed_cols))
      data.table::setcolorder(meta_res, c(fixed_cols, other_cols))
      meta_res <- meta_res[order(-meta_Z_score)]

      out_file <- file.path(
        strat_out_dir,
        paste0(strat, "_meta_GSEA_", coll, "_predictor_", pred, ".csv")
      )
      data.table::fwrite(meta_res, out_file)

      n_sig_005 <- sum(meta_res$meta_BH_FDR < 0.05, na.rm = TRUE)
      n_sig_025 <- sum(meta_res$meta_BH_FDR < 0.25, na.rm = TRUE)
      message(sprintf("  Saved %s (Pathways: %d | FDR < 0.05: %d | FDR < 0.25: %d)",
                      basename(out_file), nrow(meta_res), n_sig_005, n_sig_025))

      summary_records[[paste(strat, pred, coll, sep = "|")]] <- data.frame(
        stratum          = strat,
        csn_subunit      = pred,
        collection       = coll,
        n_pathways       = nrow(meta_res),
        n_sig_FDR_0.05   = n_sig_005,
        n_sig_FDR_0.25   = n_sig_025,
        n_up_FDR_0.05    = sum(meta_res$meta_BH_FDR < 0.05 & meta_res$meta_Z_score > 0, na.rm = TRUE),
        n_down_FDR_0.05  = sum(meta_res$meta_BH_FDR < 0.05 & meta_res$meta_Z_score < 0, na.rm = TRUE),
        weight_method    = meta_res$weight_method[1],
        stringsAsFactors = FALSE
      )
    }
  }
}

if (length(summary_records) > 0L) {
  summary_df   <- data.table::rbindlist(summary_records, use.names = TRUE)
  summary_file <- file.path(OUT_ROOT, "ALL_strata_meta_GSEA_summary.csv")
  data.table::fwrite(summary_df, summary_file)
  message(sprintf("\nSummary CSV saved: %s", summary_file))
}

# ==============================================================================
# Section 5: Reproducibility Record
# ==============================================================================

session_file <- file.path(OUT_ROOT, "sessionInfo.txt")
writeLines(
  c(
    paste("Run date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste("Project root:", BASE_DIR),
    paste("Input directory:", INPUT_DIR),
    paste("Output directory:", OUT_ROOT),
    sprintf("MIN_DATASETS = %d | Method: Liptak-Stouffer Z + BH FDR", MIN_DATASETS),
    "",
    utils::capture.output(utils::sessionInfo())
  ),
  session_file
)

message("\nAll gene-level GSEA meta-analyses completed successfully! Results saved in: ", OUT_ROOT)
