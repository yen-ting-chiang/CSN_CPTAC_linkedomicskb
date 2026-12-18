################################################################################
# CSN Subunits Phosphosite Meta-Analysis (Liptak-Stouffer)
#
# Input : Per-cohort phosphosite DPS outputs from CSN_subunits_phosphoprotein_abundance_limma_DPS.R.
# Method: Sample-size-weighted Liptak-Stouffer Z meta-analysis (effective N for TP53_interaction) with BH FDR, Q, I^2, and LOO diagnostics.
# Output: Per-stratum/predictor meta-DPS CSV tables and pan-cancer summary.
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
    dir.exists(file.path(dir_path, "CSN_subunits_phosphoprotein_abundance_limma_DPS")) ||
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
INPUT_DIR <- file.path(BASE_DIR, "CSN_subunits_phosphoprotein_abundance_limma_DPS")
OUT_ROOT  <- file.path(BASE_DIR, "CSN_subunits_phosphoprotein_abundance_limma_DPS_meta")

# Minimum number of independent cohorts in which a phosphosite must be tested
MIN_DATASETS <- 3L

dir.create(OUT_ROOT, showWarnings = FALSE, recursive = TRUE)

# ==============================================================================
# Section 2: Discover and Load Per-Cohort Limma DPS Result Files
# ==============================================================================

message("\n============================================================")
message("  CSN Subunits Phosphoprotein Abundance Pan-Cancer DPS Meta-Analysis")
message("  Project root : ", BASE_DIR)
message("  Input dir    : ", INPUT_DIR)
message("  Output dir   : ", OUT_ROOT)
message("  MIN_DATASETS : ", MIN_DATASETS)
message("============================================================\n")

all_files <- list.files(
  INPUT_DIR,
  pattern    = "_limma_DPS_predictor_.*\\.csv$",
  recursive  = TRUE,
  full.names = TRUE
)
all_files <- all_files[!grepl("^ALL_datasets_", basename(all_files))]

if (length(all_files) == 0L) {
  stop(
    "No per-cohort limma DPS result files found in: ", INPUT_DIR,
    "\nPlease run CSN_subunits_phosphoprotein_abundance_limma_DPS.R first.",
    call. = FALSE
  )
}

message(sprintf("Found %d per-cohort DPS result files. Loading ...", length(all_files)))
dt_list <- lapply(all_files, data.table::fread)
full_dt <- data.table::rbindlist(dt_list, use.names = TRUE, fill = TRUE)

req_cols <- c(
  "dataset", "stratum", "csn_subunit", "phospho_site_id",
  "ensembl_gene_id", "ensembl_gene_base", "gene_symbol", "phospho_site",
  "logFC", "p_value", "n_samples", "is_predictor"
)
missing_cols <- setdiff(req_cols, names(full_dt))
if (length(missing_cols) > 0L) {
  stop("Missing required column(s) in input files: ",
       paste(missing_cols, collapse = ", "), call. = FALSE)
}

# Backfill flanking_15mer if absent from input DPS CSVs
if (!("flanking_15mer" %in% names(full_dt))) {
  id_parts <- data.table::tstrsplit(as.character(full_dt$phospho_site_id), "|", fixed = TRUE)
  full_dt[, flanking_15mer := if (length(id_parts) >= 4L) toupper(trimws(as.character(id_parts[[4]]))) else NA_character_]
}

# Filter to finite effect sizes and p-values
full_dt <- full_dt[is.finite(p_value) & is.finite(logFC)]

# Floor p-values at smallest positive double to avoid Inf Z-scores
min_p <- .Machine$double.xmin
full_dt[p_value < min_p, p_value := min_p]
full_dt[p_value > 1,     p_value := 1]

# ==============================================================================
# Section 3: Sample-Size-Weighted Liptak-Stouffer Meta-Analysis Function
# ==============================================================================

pick_mode_char <- function(x) {
  x <- as.character(x)
  x <- x[!is.na(x) & nzchar(x)]
  if (length(x) == 0L) return(NA_character_)
  names(sort(table(x), decreasing = TRUE))[1]
}

run_stouffer_meta <- function(df, stratum = "") {
  # Guard against duplicate cohort rows for the same phosphosite
  if (anyDuplicated(df$dataset)) {
    df <- df[!duplicated(df$dataset)]
  }
  df <- df[order(df$dataset)]

  # Signed Z-score preserving effect direction
  z_scores <- sign(df$logFC) * stats::qnorm(df$p_value / 2, lower.tail = FALSE)

  # Sample-size weights: sqrt(n_eff) for interaction, sqrt(n_samples) otherwise
  n_wt_vec <- NULL
  w_method <- "unweighted"
  if (identical(stratum, "TP53_interaction")) {
    has_eff <- ("n_samples_eff" %in% names(df)) &&
      all(is.finite(df$n_samples_eff) & df$n_samples_eff > 0)
    has_arms <- all(c("n_samples_MUT", "n_samples_WT") %in% names(df)) &&
      all(is.finite(df$n_samples_MUT) & df$n_samples_MUT > 0 &
          is.finite(df$n_samples_WT)  & df$n_samples_WT  > 0)
    if (has_eff) {
      n_wt_vec <- as.numeric(df$n_samples_eff)
      w_method <- "sqrt_n_eff"
    } else if (has_arms) {
      n_mut_v  <- as.numeric(df$n_samples_MUT)
      n_wt_v   <- as.numeric(df$n_samples_WT)
      n_wt_vec <- 4 * n_mut_v * n_wt_v / (n_mut_v + n_wt_v)
      w_method <- "sqrt_n_eff"
    } else if (all(is.finite(df$n_samples) & df$n_samples > 0)) {
      n_wt_vec <- as.numeric(df$n_samples)
      w_method <- "sqrt_n_fallback"
    }
  } else if (all(is.finite(df$n_samples) & df$n_samples > 0)) {
    n_wt_vec <- as.numeric(df$n_samples)
    w_method <- "sqrt_n"
  }

  if (!is.null(n_wt_vec)) {
    w                   <- sqrt(n_wt_vec)
    total_eff_n         <- round(sum(n_wt_vec), 2)
    weighted_mean_logfc <- sum(n_wt_vec * df$logFC) / sum(n_wt_vec)
  } else {
    w                   <- rep(1, nrow(df))
    total_eff_n         <- NA_real_
    weighted_mean_logfc <- mean(df$logFC)
  }

  w_norm <- sqrt(sum(w^2))
  w_unit <- w / w_norm
  z_meta <- sum(w_unit * z_scores)
  p_meta <- 2 * stats::pnorm(abs(z_meta), lower.tail = FALSE)

  n_ds <- as.integer(nrow(df))

  # Cochran's Q and Higgins' I^2 on weighted Stouffer Z-scores
  if (n_ds > 1L) {
    cochran_Q    <- sum((z_scores - w_unit * z_meta)^2)
    cochran_Q_df <- as.integer(n_ds - 1L)
    cochran_Q_p  <- stats::pchisq(cochran_Q, df = cochran_Q_df, lower.tail = FALSE)
    i2_pct       <- if (cochran_Q > 0) max(0, (cochran_Q - cochran_Q_df) / cochran_Q) * 100 else 0
  } else {
    cochran_Q    <- NA_real_
    cochran_Q_df <- 0L
    cochran_Q_p  <- NA_real_
    i2_pct       <- NA_real_
  }

  # Leave-one-out (LOO) sensitivity diagnostics
  if (n_ds > 1L) {
    sum_wz    <- sum(w * z_scores)
    sum_w2    <- sum(w^2)
    denom_loo <- sqrt(pmax(sum_w2 - w^2, 0))
    z_loo_vec <- ifelse(denom_loo > 0, (sum_wz - w * z_scores) / denom_loo, NA_real_)
    if (z_meta > 0) {
      idx_loo  <- which.min(z_loo_vec)
      z_loo    <- z_loo_vec[idx_loo]
      p_loo    <- min(1, 2 * stats::pnorm(z_loo, lower.tail = FALSE))
      loo_cons <- all(z_loo_vec > 0)
    } else if (z_meta < 0) {
      idx_loo  <- which.max(z_loo_vec)
      z_loo    <- z_loo_vec[idx_loo]
      p_loo    <- min(1, 2 * stats::pnorm(-z_loo, lower.tail = FALSE))
      loo_cons <- all(z_loo_vec < 0)
    } else {
      idx_loo  <- which.min(abs(z_loo_vec))
      z_loo    <- z_loo_vec[idx_loo]
      p_loo    <- 1
      loo_cons <- NA
    }
    loo_driver <- as.character(df$dataset[idx_loo])
  } else {
    z_loo      <- NA_real_
    p_loo      <- NA_real_
    loo_cons   <- NA
    loo_driver <- NA_character_
  }

  list(
    ensembl_gene_id     = pick_mode_char(df$ensembl_gene_id),
    ensembl_gene_base   = pick_mode_char(df$ensembl_gene_base),
    gene_symbol         = pick_mode_char(df$gene_symbol),
    phospho_site        = pick_mode_char(df$phospho_site),
    flanking_15mer      = pick_mode_char(df$flanking_15mer),
    meta_Z_score        = z_meta,
    meta_p_value        = p_meta,
    mean_logFC          = mean(df$logFC),
    median_logFC        = stats::median(df$logFC),
    weighted_mean_logFC = weighted_mean_logfc,
    cochran_Q           = cochran_Q,
    cochran_Q_df        = cochran_Q_df,
    cochran_Q_p         = cochran_Q_p,
    I2_pct              = i2_pct,
    z_LOO               = z_loo,
    p_LOO               = p_loo,
    loo_sign_consistent = loo_cons,
    loo_driver_dataset  = loo_driver,
    n_datasets          = n_ds,
    n_up_datasets       = as.integer(sum(df$logFC > 0)),
    n_down_datasets     = as.integer(sum(df$logFC < 0)),
    n_up_sig_datasets   = as.integer(sum(df$logFC > 0 & df$p_value < 0.05)),
    n_down_sig_datasets = as.integer(sum(df$logFC < 0 & df$p_value < 0.05)),
    total_samples       = as.integer(sum(df$n_samples, na.rm = TRUE)),
    total_eff_samples   = total_eff_n,
    weight_method       = w_method,
    is_predictor        = any(as.logical(df$is_predictor), na.rm = TRUE),
    datasets            = paste(df$dataset, collapse = "|")
  )
}

# ==============================================================================
# Section 4: Execute Meta-Analysis per Stratum and Predictor
# ==============================================================================

strata <- sort(unique(full_dt$stratum))
summary_records <- list()

for (strat in strata) {
  strat_dt   <- full_dt[stratum == strat]
  predictors <- unique(strat_dt$csn_subunit)

  strat_out_dir <- file.path(OUT_ROOT, strat)
  dir.create(strat_out_dir, recursive = TRUE, showWarnings = FALSE)

  if (identical(strat, "TP53_interaction") &&
      !("n_samples_eff" %in% names(strat_dt)) &&
      !all(c("n_samples_MUT", "n_samples_WT") %in% names(strat_dt))) {
    warning(
      "TP53_interaction input lacks 'n_samples_eff' (and per-arm counts); ",
      "falling back to total n_samples. Re-run upstream limma_DPS.R for exact N_eff weighting.",
      call. = FALSE
    )
  }

  for (pred in predictors) {
    message(sprintf("Processing Stratum: %s | Predictor: %s", strat, pred))
    pred_dt <- strat_dt[csn_subunit == pred]
    if (nrow(pred_dt) == 0L) next

    # Group by canonical phosphosite ID for cross-cohort alignment
    meta_res <- pred_dt[, run_stouffer_meta(.SD, stratum = strat), by = .(phospho_site_id)]
    meta_res <- meta_res[n_datasets >= MIN_DATASETS]

    if (nrow(meta_res) == 0L) {
      message(sprintf("  No phosphosites passed MIN_DATASETS >= %d. Skipping.", MIN_DATASETS))
      next
    }

    # Compute BH FDR across non-predictor target phosphosites
    meta_res[, meta_BH_FDR := NA_real_]
    target_idx <- which(!meta_res$is_predictor & is.finite(meta_res$meta_p_value))
    if (length(target_idx) > 0L) {
      meta_res[target_idx, meta_BH_FDR := stats::p.adjust(meta_p_value, method = "BH")]
    }

    col_order <- c(
      "phospho_site_id", "ensembl_gene_id", "ensembl_gene_base",
      "gene_symbol", "phospho_site", "flanking_15mer",
      "meta_p_value", "meta_BH_FDR", "meta_Z_score",
      "mean_logFC", "median_logFC", "weighted_mean_logFC",
      "cochran_Q", "cochran_Q_df", "cochran_Q_p", "I2_pct",
      "z_LOO", "p_LOO", "loo_sign_consistent", "loo_driver_dataset",
      "n_datasets", "n_up_datasets", "n_down_datasets",
      "n_up_sig_datasets", "n_down_sig_datasets",
      "total_samples", "total_eff_samples", "weight_method",
      "is_predictor", "datasets"
    )
    data.table::setcolorder(meta_res, col_order)
    meta_res <- meta_res[order(meta_p_value, -abs(meta_Z_score))]

    out_file <- file.path(
      strat_out_dir,
      paste0(strat, "_meta_limma_DPS_predictor_", pred, ".csv")
    )
    data.table::fwrite(meta_res, out_file)

    n_target  <- sum(!meta_res$is_predictor)
    n_sig_005 <- sum(!meta_res$is_predictor & meta_res$meta_BH_FDR < 0.05, na.rm = TRUE)
    n_sig_010 <- sum(!meta_res$is_predictor & meta_res$meta_BH_FDR < 0.10, na.rm = TRUE)
    n_up_005  <- sum(!meta_res$is_predictor & meta_res$meta_BH_FDR < 0.05 & meta_res$meta_Z_score > 0, na.rm = TRUE)
    n_dn_005  <- sum(!meta_res$is_predictor & meta_res$meta_BH_FDR < 0.05 & meta_res$meta_Z_score < 0, na.rm = TRUE)

    message(sprintf(
      "  Saved %s (Sites: %d | FDR < 0.05: %d [up=%d, down=%d])",
      basename(out_file), n_target, n_sig_005, n_up_005, n_dn_005
    ))

    summary_records[[paste(strat, pred, sep = "|")]] <- data.frame(
      stratum          = strat,
      csn_subunit      = pred,
      n_sites_tested   = as.integer(n_target),
      n_sig_FDR_0.05   = as.integer(n_sig_005),
      n_sig_FDR_0.10   = as.integer(n_sig_010),
      n_up_FDR_0.05    = as.integer(n_up_005),
      n_down_FDR_0.05  = as.integer(n_dn_005),
      weight_method    = paste(unique(meta_res$weight_method), collapse = "|"),
      stringsAsFactors = FALSE
    )
  }
}

if (length(summary_records) > 0L) {
  summary_df   <- data.table::rbindlist(summary_records, use.names = TRUE)
  summary_file <- file.path(OUT_ROOT, "ALL_strata_meta_limma_DPS_summary.csv")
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
    sprintf(
      "MIN_DATASETS = %d | Method: Liptak-Stouffer Z (sqrt(n) single-arm; sqrt(N_eff) TP53_interaction) + Cochran Q/I2 + LOO + BH FDR",
      MIN_DATASETS
    ),
    "",
    utils::capture.output(utils::sessionInfo())
  ),
  session_file
)

message("\nAll DPS meta-analyses completed successfully! Results saved in: ", OUT_ROOT)
