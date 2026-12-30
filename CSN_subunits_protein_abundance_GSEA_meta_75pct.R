################################################################################
# CSN Subunits Protein GSEA Pan-Cancer Meta-Analysis (Liptak-Stouffer, 75% Completeness)
#
# Input : Per-cohort protein GSEA outputs from CSN_subunits_protein_abundance_GSEA_75pct.R.
# Method: Sample-size-weighted Liptak-Stouffer Z meta-analysis (effective N for TP53_interaction) with BH FDR, Q, I^2, and LOO diagnostics.
# Output: Per-stratum/predictor meta-GSEA CSV tables and pan-cancer summary (75% sensitivity).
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
    dir.exists(file.path(dir_path, "CSN_subunits_protein_abundance_GSEA_75pct")) ||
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

BASE_DIR  <- resolve_base_path()
INPUT_DIR <- file.path(BASE_DIR, "CSN_subunits_protein_abundance_GSEA_75pct")
OUT_ROOT  <- file.path(BASE_DIR, "CSN_subunits_protein_abundance_GSEA_meta_75pct")

# Minimum number of cohorts required for meta-analysis of a pathway
MIN_DATASETS <- 3L

dir.create(OUT_ROOT, showWarnings = FALSE, recursive = TRUE)

# ==============================================================================
# Section 2: Load GSEA Input Files
# ==============================================================================

message("\n============================================================")
message("  CSN Subunits Protein Abundance Pan-Cancer GSEA Meta-Analysis")
message("  Project root : ", BASE_DIR)
message("  Input dir    : ", INPUT_DIR)
message("  Output dir   : ", OUT_ROOT)
message("  MIN_DATASETS : ", MIN_DATASETS)
message("============================================================\n")

grand_file <- file.path(
  INPUT_DIR,
  "ALL_datasets_ALL_strata_GSEA_all_collections_all_CSN_subunits.csv"
)

if (file.exists(grand_file)) {
  message("Loading grand combined GSEA file: ", basename(grand_file))
  full_dt <- data.table::fread(grand_file)
} else {
  message("Grand combined file not found; scanning per-cohort GSEA CSVs ...")
  all_files <- list.files(
    INPUT_DIR,
    pattern    = "_GSEA_.*_predictor_.*\\.csv$",
    recursive  = TRUE,
    full.names = TRUE
  )
  all_files <- all_files[!grepl("^ALL_datasets_", basename(all_files))]
  if (length(all_files) == 0L) {
    stop(
      "No GSEA result files found in: ", INPUT_DIR,
      "\nPlease run CSN_subunits_protein_abundance_GSEA_75pct.R first.",
      call. = FALSE
    )
  }
  message(sprintf("Found %d per-cohort GSEA files. Loading ...", length(all_files)))
  full_dt <- data.table::rbindlist(lapply(all_files, data.table::fread), use.names = TRUE, fill = TRUE)
}

req_cols <- c("dataset", "stratum", "csn_subunit", "collection", "pathway", "NES", "pval", "size")
missing_cols <- setdiff(req_cols, names(full_dt))
if (length(missing_cols) > 0L) {
  stop("Missing required column(s) in GSEA input: ",
       paste(missing_cols, collapse = ", "), call. = FALSE)
}

has_n_samples <- ("n_samples" %in% names(full_dt)) && any(is.finite(full_dt$n_samples) & full_dt$n_samples > 0)
has_n_eff     <- ("n_samples_eff" %in% names(full_dt)) && any(is.finite(full_dt$n_samples_eff) & full_dt$n_samples_eff > 0)
message(sprintf(
  "Weighting mode: %s",
  if (has_n_samples && has_n_eff) {
    "Liptak-Stouffer (w = sqrt(n_samples) single-arm; w = sqrt(n_samples_eff) TP53_interaction)"
  } else if (has_n_samples) {
    "Sample-size-weighted Liptak-Stouffer (w = sqrt(n_samples); 'n_samples_eff' absent)"
  } else {
    "Unweighted Stouffer (w = 1; 'n_samples' column unavailable)"
  }
))

full_dt <- full_dt[is.finite(pval) & is.finite(NES)]

min_p <- .Machine$double.xmin
full_dt[pval < min_p, pval := min_p]
full_dt[pval > 1,     pval := 1]

# ==============================================================================
# Section 3: Liptak-Stouffer GSEA Meta-Analysis Function
# ==============================================================================

run_stouffer_meta_gsea <- function(df, stratum = "") {
  if (anyDuplicated(df$dataset)) {
    df <- df[!duplicated(df$dataset)]
  }
  df <- df[order(df$dataset)]

  z_scores <- sign(df$NES) * stats::qnorm(df$pval / 2, lower.tail = FALSE)

  has_n_tot <- ("n_samples" %in% names(df)) &&
    all(is.finite(df$n_samples) & df$n_samples > 0)
  total_n <- if (has_n_tot) as.integer(sum(df$n_samples)) else NA_integer_

  # Sample-size weights: sqrt(n_samples_eff) for interaction, sqrt(n_samples) otherwise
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
    } else if (has_n_tot) {
      n_wt_vec <- as.numeric(df$n_samples)
      w_method <- "sqrt_n_fallback"
    }
  } else if (has_n_tot) {
    n_wt_vec <- as.numeric(df$n_samples)
    w_method <- "sqrt_n"
  }

  if (!is.null(n_wt_vec)) {
    w           <- sqrt(n_wt_vec)
    total_eff_n <- round(sum(n_wt_vec), 2)
    w_mean_nes  <- sum(n_wt_vec * df$NES) / sum(n_wt_vec)
  } else {
    w           <- rep(1, nrow(df))
    total_eff_n <- NA_real_
    w_mean_nes  <- mean(df$NES)
  }

  w_norm <- sqrt(sum(w^2))
  w_unit <- w / w_norm
  z_meta <- sum(w_unit * z_scores)
  p_meta <- 2 * stats::pnorm(abs(z_meta), lower.tail = FALSE)

  n_ds   <- as.integer(nrow(df))
  n_up   <- as.integer(sum(df$NES > 0))
  n_down <- as.integer(sum(df$NES < 0))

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

  up_idx   <- which(df$NES > 0 & df$pval < 0.05)
  down_idx <- which(df$NES < 0 & df$pval < 0.05)

  has_padj <- "padj" %in% names(df)
  n_up_fdr05   <- if (has_padj) sum(df$NES > 0 & is.finite(df$padj) & df$padj < 0.05) else NA_integer_
  n_down_fdr05 <- if (has_padj) sum(df$NES < 0 & is.finite(df$padj) & df$padj < 0.05) else NA_integer_

  list(
    meta_Z_score          = z_meta,
    meta_p_value          = p_meta,
    mean_NES              = mean(df$NES),
    median_NES            = stats::median(df$NES),
    weighted_mean_NES     = w_mean_nes,
    sd_NES                = if (n_ds > 1L) stats::sd(df$NES) else NA_real_,
    cochran_Q             = cochran_Q,
    cochran_Q_df          = cochran_Q_df,
    cochran_Q_p           = cochran_Q_p,
    I2_pct                = i2_pct,
    z_LOO                 = z_loo,
    p_LOO                 = p_loo,
    loo_sign_consistent   = loo_cons,
    loo_driver_dataset    = loo_driver,
    mean_size             = round(mean(df$size)),
    n_datasets            = n_ds,
    n_up_datasets         = n_up,
    n_down_datasets       = n_down,
    total_samples         = total_n,
    total_eff_samples     = total_eff_n,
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

  if (identical(strat, "TP53_interaction") &&
      !("n_samples_eff" %in% names(strat_dt)) &&
      !all(c("n_samples_MUT", "n_samples_WT") %in% names(strat_dt))) {
    warning(
      "TP53_interaction input lacks 'n_samples_eff' (and per-arm counts); ",
      "falling back to total n_samples. Re-run upstream GSEA_75pct script for exact N_eff weighting.",
      call. = FALSE
    )
  }

  for (pred in predictors) {
    for (coll in collections) {
      message(sprintf("Processing Stratum: %s | Predictor: %s | Collection: %s",
                      strat, pred, coll))

      pred_coll_dt <- strat_dt[csn_subunit == pred & collection == coll]
      if (nrow(pred_coll_dt) == 0L) next

      # Deduplicate any accidental duplicate (pathway, dataset) pairs
      pred_coll_dt <- unique(pred_coll_dt, by = c("pathway", "dataset"))

      meta_res <- pred_coll_dt[, run_stouffer_meta_gsea(.SD, stratum = strat), by = .(pathway)]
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
        "n_up_datasets", "n_down_datasets",
        "n_up_sig_datasets", "up_sig_datasets",
        "n_down_sig_datasets", "down_sig_datasets",
        "n_up_fdr05_datasets", "n_down_fdr05_datasets",
        "stratum", "collection", "csn_subunit",
        "meta_p_value", "meta_BH_FDR", "meta_Z_score",
        "mean_NES", "median_NES", "weighted_mean_NES", "sd_NES",
        "cochran_Q", "cochran_Q_df", "cochran_Q_p", "I2_pct",
        "z_LOO", "p_LOO", "loo_sign_consistent", "loo_driver_dataset",
        "mean_size", "n_datasets", "total_samples", "total_eff_samples",
        "weight_method", "datasets"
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
        weight_method    = paste(unique(meta_res$weight_method), collapse = "|"),
        stringsAsFactors = FALSE
      )
    }
  }
}

if (length(summary_records) > 0L) {
  summary_df <- data.table::rbindlist(summary_records, use.names = TRUE)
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
    sprintf(
      "MIN_DATASETS = %d | Method: Liptak-Stouffer Z (sqrt(n) single-arm; sqrt(N_eff) TP53_interaction) + Cochran Q/I2 + LOO + BH FDR",
      MIN_DATASETS
    ),
    "",
    utils::capture.output(utils::sessionInfo())
  ),
  session_file
)

message("\nAll GSEA meta-analyses completed successfully! Results saved in: ", OUT_ROOT)
