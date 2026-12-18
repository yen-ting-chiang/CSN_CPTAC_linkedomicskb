################################################################################
# CSN Subunits vs Cell-Type Partial Correlation Pan-Cancer Meta-Analysis
#
# Input : Per-cohort partial correlation outputs from CSN_subunits_protein_abundance_cell_type_correlation.R (PurityAdj and NoPurity).
# Method: DerSimonian-Laird random-effects Fisher-z meta-analysis (with fixed-effect, Stouffer-Z, Spearman, Q, I^2, and LOO diagnostics).
# Output: Per-stratum/method/predictor meta-analysis CSV tables and pan-cancer summaries.
################################################################################

# ==============================================================================
# Section 0: Package Verification and Loading
# ==============================================================================

required_cran <- c("data.table")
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
})

# ==============================================================================
# Section 1: Portable Path Resolution and Global Configuration
# ==============================================================================

#' Resolve project root directory portably across macOS, Windows, and Linux
resolve_base_path <- function() {
  is_project_root <- function(dir_path) {
    dir.exists(file.path(dir_path, "CSN_subunits_protein_abundance_cell_type_correlation")) ||
      file.exists(file.path(dir_path, "CSN_CPTAC_linkedomicskb.Rproj")) ||
      file.exists(file.path(
        dir_path, "BRCA",
        "BRCA_proteomics_gene_abundance_log2_reference_intensity_normalized_Tumor.txt"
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
    script_dir <- dirname(sub("^--file=", "", file_arg[1]))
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
    "Could not locate project root relative to current working directory (",
    getwd(), "). Please open CSN_CPTAC_linkedomicskb.Rproj or setwd() ",
    "to the project root before running this script.",
    call. = FALSE
  )
}

BASE_DIR  <- resolve_base_path()
INPUT_DIR <- file.path(BASE_DIR, "CSN_subunits_protein_abundance_cell_type_correlation")
OUT_ROOT  <- file.path(BASE_DIR, "CSN_subunits_protein_abundance_cell_type_correlation_meta")

# Minimum number of cohorts in which a cell type must be estimable
MIN_DATASETS <- 3L

# Covariate adjustment modes mirrored from upstream cell_type_correlation.R
COVARIATE_MODES  <- c("PurityAdj", "NoPurity")
NO_PURITY_SUBDIR <- "NoPurity_SexAge_only"

dir.create(OUT_ROOT, showWarnings = FALSE, recursive = TRUE)

# ==============================================================================
# Section 2: Exact Meta-Analysis Helper Functions
# ==============================================================================

#' DerSimonian-Laird random-effects and fixed-effect inverse-variance meta-analysis
dl_meta_from_yi_vi <- function(yi, vi) {
  ok <- is.finite(yi) & is.finite(vi) & (vi > 0)
  yi <- as.numeric(yi[ok])
  vi <- as.numeric(vi[ok])
  k  <- length(yi)

  if (k < 1L) {
    return(list(
      k        = 0L,
      mu_fe    = NA_real_, se_fe = NA_real_, z_fe = NA_real_, p_fe = NA_real_,
      ci_fe_lo = NA_real_, ci_fe_hi = NA_real_,
      mu_re    = NA_real_, se_re = NA_real_, z_re = NA_real_, p_re = NA_real_,
      ci_re_lo = NA_real_, ci_re_hi = NA_real_,
      het_Q    = NA_real_, het_Q_df = NA_integer_, het_Q_p = NA_real_,
      het_I2   = NA_real_, het_tau2 = NA_real_
    ))
  }

  z_crit <- stats::qnorm(0.975)

  # Fixed-Effect inverse-variance pooling
  w_fe     <- 1 / vi
  sum_w    <- sum(w_fe)
  mu_fe    <- sum(w_fe * yi) / sum_w
  se_fe    <- sqrt(1 / sum_w)
  z_fe     <- mu_fe / se_fe
  p_fe     <- 2 * stats::pnorm(abs(z_fe), lower.tail = FALSE)
  ci_fe_lo <- mu_fe - z_crit * se_fe
  ci_fe_hi <- mu_fe + z_crit * se_fe

  # Heterogeneity: Cochran's Q, Higgins' I^2 (%), DerSimonian-Laird tau^2
  if (k >= 2L) {
    Q       <- sum(w_fe * (yi - mu_fe)^2)
    Q_df    <- as.integer(k - 1L)
    Q_p     <- stats::pchisq(Q, df = Q_df, lower.tail = FALSE)
    I2      <- if (Q > 0) max(0, (Q - Q_df) / Q) * 100 else 0
    C_const <- sum_w - sum(w_fe^2) / sum_w
    tau2    <- if (C_const > 0) max(0, (Q - Q_df) / C_const) else 0
  } else {
    Q    <- 0
    Q_df <- 0L
    Q_p  <- NA_real_
    I2   <- 0
    tau2 <- 0
  }

  # Random-Effects (DerSimonian-Laird) pooling
  w_re     <- 1 / (vi + tau2)
  sum_wre  <- sum(w_re)
  mu_re    <- sum(w_re * yi) / sum_wre
  se_re    <- sqrt(1 / sum_wre)
  z_re     <- mu_re / se_re
  p_re     <- 2 * stats::pnorm(abs(z_re), lower.tail = FALSE)
  ci_re_lo <- mu_re - z_crit * se_re
  ci_re_hi <- mu_re + z_crit * se_re

  list(
    k        = as.integer(k),
    mu_fe    = mu_fe, se_fe = se_fe, z_fe = z_fe, p_fe = p_fe,
    ci_fe_lo = ci_fe_lo, ci_fe_hi = ci_fe_hi,
    mu_re    = mu_re, se_re = se_re, z_re = z_re, p_re = p_re,
    ci_re_lo = ci_re_lo, ci_re_hi = ci_re_hi,
    het_Q    = Q, het_Q_df = Q_df, het_Q_p = Q_p,
    het_I2   = I2, het_tau2 = tau2
  )
}

#' Pan-cancer meta-analysis for one (stratum, prefix, predictor, cell_type)
run_combined_meta_corr <- function(sub_dt) {
  # Deduplicate cohorts and sort by dataset
  if (anyDuplicated(sub_dt$dataset)) {
    sub_dt <- sub_dt[!duplicated(dataset)]
  }
  sub_dt <- sub_dt[order(dataset)]

  n_ds <- as.integer(nrow(sub_dt))

  # --- 1. Sample-size-weighted Liptak-Stouffer Z-score ---
  p_for_z <- pmax(pmin(as.numeric(sub_dt$p_value), 1), .Machine$double.xmin)
  z_stouf <- sign(sub_dt$pearson_r) * stats::qnorm(p_for_z / 2, lower.tail = FALSE)

  use_n_weight <- all(is.finite(sub_dt$n_samples) & sub_dt$n_samples > 0)
  if (use_n_weight) {
    w_s <- sqrt(sub_dt$n_samples)
  } else {
    w_s <- rep(1, n_ds)
  }
  stouffer_Z <- sum(w_s * z_stouf) / sqrt(sum(w_s^2))
  stouffer_p <- 2 * stats::pnorm(abs(stouffer_Z), lower.tail = FALSE)

  # --- 2. Exact within-study variance for partial Pearson Fisher's z ---
  if ("df" %in% names(sub_dt) && all(is.finite(as.numeric(sub_dt$df)))) {
    z_df     <- as.numeric(sub_dt$df) - 1
    var_mode <- "exact_partial_df_minus_1"
  } else if ("n_covariates" %in% names(sub_dt) &&
             all(is.finite(as.numeric(sub_dt$n_samples)) & is.finite(as.numeric(sub_dt$n_covariates)))) {
    z_df     <- as.numeric(sub_dt$n_samples) - 3 - as.numeric(sub_dt$n_covariates)
    var_mode <- "exact_partial_n_minus_3_minus_k"
  } else {
    z_df     <- as.numeric(sub_dt$n_samples) - 3
    var_mode <- "fallback_bivariate_n_minus_3"
  }

  r_clamped <- pmin(pmax(as.numeric(sub_dt$pearson_r), -0.9999999), 0.9999999)
  yi_pear   <- atanh(r_clamped)
  vi_pear   <- ifelse(is.finite(z_df) & z_df >= 1, 1 / z_df, NA_real_)

  dl_pear <- dl_meta_from_yi_vi(yi_pear, vi_pear)

  # --- 3. Spearman rank-based sensitivity meta-analysis ---
  sp_re_rho <- NA_real_
  sp_re_Z   <- NA_real_
  sp_re_p   <- NA_real_
  sp_k      <- 0L

  if ("spearman_rho" %in% names(sub_dt)) {
    rho_raw <- as.numeric(sub_dt$spearman_rho)
    ok_sp   <- is.finite(rho_raw) & is.finite(z_df) & (z_df >= 1)
    if (sum(ok_sp) >= MIN_DATASETS) {
      rho_cl <- pmin(pmax(rho_raw[ok_sp], -0.9999999), 0.9999999)
      yi_sp  <- atanh(rho_cl)
      # Partial-correlation Fisher-z variance for Spearman rho
      vi_sp  <- (1 + (rho_cl^2) / 2) / z_df[ok_sp]
      dl_sp  <- dl_meta_from_yi_vi(yi_sp, vi_sp)
      sp_re_rho <- tanh(dl_sp$mu_re)
      sp_re_Z   <- dl_sp$z_re
      sp_re_p   <- dl_sp$p_re
      sp_k      <- dl_sp$k
    }
  }

  # --- 4. Shared replication & descriptive summary metrics ---
  n_pos <- as.integer(sum(sub_dt$pearson_r > 0))
  n_neg <- as.integer(sum(sub_dt$pearson_r < 0))
  dir_consistency <- max(n_pos, n_neg) / n_ds

  pos_sig_idx <- which(sub_dt$pearson_r > 0 & sub_dt$p_value < 0.05)
  neg_sig_idx <- which(sub_dt$pearson_r < 0 & sub_dt$p_value < 0.05)

  has_fdr <- "BH_FDR" %in% names(sub_dt)
  n_pos_fdr05 <- if (has_fdr) {
    as.integer(sum(sub_dt$pearson_r > 0 & is.finite(sub_dt$BH_FDR) & sub_dt$BH_FDR < 0.05))
  } else {
    NA_integer_
  }
  n_neg_fdr05 <- if (has_fdr) {
    as.integer(sum(sub_dt$pearson_r < 0 & is.finite(sub_dt$BH_FDR) & sub_dt$BH_FDR < 0.05))
  } else {
    NA_integer_
  }

  w_n <- ifelse(is.finite(sub_dt$n_samples) & sub_dt$n_samples > 0, sub_dt$n_samples, 1)
  w_mean_r <- sum(w_n * sub_dt$pearson_r) / sum(w_n)
  tot_n    <- if (any(is.finite(sub_dt$n_samples))) as.integer(sum(sub_dt$n_samples, na.rm = TRUE)) else NA_integer_

  list(
    # Random-Effects Fisher's z (Primary)
    fisher_RE_p_value      = dl_pear$p_re,
    fisher_RE_Z_score      = dl_pear$z_re,
    fisher_RE_meta_r       = tanh(dl_pear$mu_re),
    fisher_RE_r_CI_lower   = tanh(dl_pear$ci_re_lo),
    fisher_RE_r_CI_upper   = tanh(dl_pear$ci_re_hi),
    fisher_RE_z_mean       = dl_pear$mu_re,
    fisher_RE_z_se         = dl_pear$se_re,
    # Cross-cohort heterogeneity diagnostics
    het_Q                  = dl_pear$het_Q,
    het_Q_df               = dl_pear$het_Q_df,
    het_Q_p_value          = dl_pear$het_Q_p,
    het_I2_pct             = dl_pear$het_I2,
    het_tau2               = dl_pear$het_tau2,
    # Fixed-effect Fisher's z
    fisher_p_value         = dl_pear$p_fe,
    fisher_Z_score         = dl_pear$z_fe,
    fisher_meta_r          = tanh(dl_pear$mu_fe),
    fisher_r_CI_lower      = tanh(dl_pear$ci_fe_lo),
    fisher_r_CI_upper      = tanh(dl_pear$ci_fe_hi),
    fisher_z_mean          = dl_pear$mu_fe,
    fisher_z_se            = dl_pear$se_fe,
    # Liptak-Stouffer Z-score
    stouffer_p_value       = stouffer_p,
    stouffer_Z_score       = stouffer_Z,
    # Spearman sensitivity meta-analysis
    spearman_RE_meta_rho   = sp_re_rho,
    spearman_RE_Z_score    = sp_re_Z,
    spearman_RE_p_value    = sp_re_p,
    spearman_n_datasets    = as.integer(sp_k),
    # Shared replication & summary metrics
    weighted_mean_pearson_r = w_mean_r,
    mean_pearson_r          = mean(sub_dt$pearson_r),
    sd_pearson_r            = if (n_ds > 1L) stats::sd(sub_dt$pearson_r) else NA_real_,
    n_datasets              = n_ds,
    n_datasets_fisher       = dl_pear$k,
    total_samples           = tot_n,
    n_positive              = n_pos,
    n_negative              = n_neg,
    direction_consistency   = dir_consistency,
    n_pos_sig_datasets      = as.integer(length(pos_sig_idx)),
    pos_sig_datasets        = if (length(pos_sig_idx) > 0L) paste(sub_dt$dataset[pos_sig_idx], collapse = "|") else "",
    n_neg_sig_datasets      = as.integer(length(neg_sig_idx)),
    neg_sig_datasets        = if (length(neg_sig_idx) > 0L) paste(sub_dt$dataset[neg_sig_idx], collapse = "|") else "",
    n_pos_fdr05_datasets    = n_pos_fdr05,
    n_neg_fdr05_datasets    = n_neg_fdr05,
    variance_method         = var_mode,
    datasets                = paste(sub_dt$dataset, collapse = "|")
  )
}

# ==============================================================================
# Section 3: Mode-Aware Pan-Cancer Meta-Analysis Runner
# ==============================================================================

run_meta_for_covariate_mode <- function(cov_mode, base_input_dir, base_out_root) {
  is_purity_adj <- identical(cov_mode, "PurityAdj")
  mode_in_dir   <- if (is_purity_adj) base_input_dir else file.path(base_input_dir, NO_PURITY_SUBDIR)
  mode_out_root <- if (is_purity_adj) base_out_root  else file.path(base_out_root,  NO_PURITY_SUBDIR)

  if (!dir.exists(mode_in_dir)) {
    message(sprintf("[%s] Input directory not found (%s); skipping mode.", cov_mode, mode_in_dir))
    return(invisible(NULL))
  }

  all_files <- list.files(
    mode_in_dir,
    pattern    = "_correlation_predictor_.*\\.csv$",
    recursive  = TRUE,
    full.names = TRUE
  )
  # Exclude combined summaries, MUT-vs-WT diffs, and nested NoPurity directory
  all_files <- all_files[!grepl("^ALL_", basename(all_files))]
  all_files <- all_files[!grepl("TP53_MUT_vs_WT_diff", all_files, fixed = TRUE)]
  if (is_purity_adj) {
    all_files <- all_files[!grepl(paste0("(^|/|\\\\)", NO_PURITY_SUBDIR, "(/|\\\\)"), all_files)]
  }

  if (length(all_files) == 0L) {
    if (is_purity_adj) {
      stop(
        "No per-cohort correlation result files found in: ", mode_in_dir,
        "\nPlease run CSN_subunits_protein_abundance_cell_type_correlation.R first.",
        call. = FALSE
      )
    } else {
      message(sprintf("[%s] No per-cohort correlation files found in %s; skipping mode.",
                      cov_mode, mode_in_dir))
      return(invisible(NULL))
    }
  }

  dir.create(mode_out_root, showWarnings = FALSE, recursive = TRUE)

  message("\n############################################################")
  message(sprintf("  Covariate Mode : %s", cov_mode))
  message(sprintf("  Input dir      : %s", mode_in_dir))
  message(sprintf("  Output dir     : %s", mode_out_root))
  message(sprintf("  MIN_DATASETS   : %d", MIN_DATASETS))
  message("############################################################\n")

  message(sprintf("[%s] Found %d per-cohort result files. Loading ...", cov_mode, length(all_files)))
  dt_list <- lapply(all_files, data.table::fread)
  full_dt <- data.table::rbindlist(dt_list, use.names = TRUE, fill = TRUE)

  req_cols <- c(
    "dataset", "stratum", "prefix", "predictor",
    "cell_type", "cell_type_col",
    "pearson_r", "t_statistic", "p_value", "n_samples"
  )
  missing_cols <- setdiff(req_cols, names(full_dt))
  if (length(missing_cols) > 0L) {
    stop(
      "[", cov_mode, "] Missing required column(s) in input files: ",
      paste(missing_cols, collapse = ", "),
      call. = FALSE
    )
  }

  # Coerce numeric columns and retain finite correlation results
  full_dt[, `:=`(
    pearson_r = as.numeric(pearson_r),
    p_value   = as.numeric(p_value),
    n_samples = as.numeric(n_samples)
  )]
  full_dt <- full_dt[is.finite(p_value) & is.finite(pearson_r)]
  full_dt[p_value > 1, p_value := 1]
  full_dt[p_value < 0, p_value := 0]

  # Deduplicate repeated (dataset, stratum, prefix, predictor, cell_type) rows
  n_before_dedup <- nrow(full_dt)
  full_dt <- unique(full_dt, by = c("dataset", "stratum", "prefix", "predictor", "cell_type_col"))
  if (nrow(full_dt) < n_before_dedup) {
    message(sprintf("[%s] Removed %d duplicate record(s) across input files.",
                    cov_mode, n_before_dedup - nrow(full_dt)))
  }

  has_df_col       <- ("df" %in% names(full_dt)) && any(is.finite(as.numeric(full_dt$df)))
  has_ncov_col     <- ("n_covariates" %in% names(full_dt)) && any(is.finite(as.numeric(full_dt$n_covariates)))
  has_spearman_col <- all(c("spearman_rho", "spearman_p_value") %in% names(full_dt)) &&
    any(is.finite(as.numeric(full_dt$spearman_rho)))

  message(sprintf("[%s] Total finite records loaded : %d", cov_mode, nrow(full_dt)))
  message(sprintf("[%s] Strata found                : %s", cov_mode, paste(sort(unique(full_dt$stratum)), collapse = ", ")))
  message(sprintf("[%s] Prefixes found              : %s", cov_mode, paste(sort(unique(full_dt$prefix)), collapse = ", ")))
  message(sprintf("[%s] Predictors found            : %d", cov_mode, length(unique(full_dt$predictor))))
  message(sprintf(
    "[%s] Fisher's z variance mode    : %s",
    cov_mode,
    if (has_df_col) "Exact partial-correlation variance 1 / (df - 1) = 1 / (n - 3 - k)"
    else if (has_ncov_col) "Exact partial-correlation variance 1 / (n - 3 - k)"
    else "Fallback bivariate variance 1 / (n - 3) [df/n_covariates unavailable]"
  ))
  message(sprintf(
    "[%s] Spearman sensitivity meta   : %s\n",
    cov_mode,
    if (has_spearman_col) "Enabled (rank-correlation variance + DerSimonian-Laird RE)" else "Not present in input"
  ))

  strata   <- sort(unique(full_dt$stratum))
  prefixes <- sort(unique(full_dt$prefix))

  all_meta_results <- list()

  for (strat in strata) {
    for (pfx in prefixes) {
      sub_dt <- full_dt[stratum == strat & prefix == pfx]
      if (nrow(sub_dt) == 0L) next

      predictors  <- unique(sub_dt$predictor)
      pfx_out_dir <- file.path(mode_out_root, strat, pfx)
      dir.create(pfx_out_dir, recursive = TRUE, showWarnings = FALSE)

      for (pred in predictors) {
        message(sprintf("[%s] Processing Stratum: %s | Prefix: %s | Predictor: %s",
                        cov_mode, strat, pfx, pred))

        pred_dt <- sub_dt[predictor == pred]
        pred_dt <- unique(pred_dt, by = c("cell_type_col", "dataset"))

        meta_res <- pred_dt[, run_combined_meta_corr(.SD), by = .(cell_type, cell_type_col)]
        meta_res <- meta_res[n_datasets >= MIN_DATASETS & n_datasets_fisher >= MIN_DATASETS]

        if (nrow(meta_res) == 0L) {
          message(sprintf("  No cell types passed MIN_DATASETS >= %d. Skipping.", MIN_DATASETS))
          next
        }

        # Apply Benjamini-Hochberg FDR across all qualifying cell types
        meta_res[, `:=`(
          fisher_RE_BH_FDR   = NA_real_,
          fisher_BH_FDR      = NA_real_,
          stouffer_BH_FDR    = NA_real_,
          spearman_RE_BH_FDR = NA_real_
        )]

        ok_re <- is.finite(meta_res$fisher_RE_p_value)
        if (any(ok_re)) meta_res[ok_re, fisher_RE_BH_FDR := stats::p.adjust(fisher_RE_p_value, method = "BH")]

        ok_fe <- is.finite(meta_res$fisher_p_value)
        if (any(ok_fe)) meta_res[ok_fe, fisher_BH_FDR := stats::p.adjust(fisher_p_value, method = "BH")]

        ok_st <- is.finite(meta_res$stouffer_p_value)
        if (any(ok_st)) meta_res[ok_st, stouffer_BH_FDR := stats::p.adjust(stouffer_p_value, method = "BH")]

        ok_sp <- is.finite(meta_res$spearman_RE_p_value)
        if (any(ok_sp)) meta_res[ok_sp, spearman_RE_BH_FDR := stats::p.adjust(spearman_RE_p_value, method = "BH")]

        # Add metadata columns
        meta_res[, `:=`(stratum = strat, prefix = pfx, predictor = pred, covariate_mode = cov_mode)]

        # Merge per-cohort r and p-value columns
        wide_dt <- data.table::dcast(
          pred_dt[cell_type_col %in% meta_res$cell_type_col],
          cell_type_col ~ dataset,
          value.var = c("pearson_r", "p_value")
        )
        meta_res <- merge(meta_res, wide_dt, by = "cell_type_col", all.x = TRUE)

        fixed_cols <- c(
          "stratum", "prefix", "predictor", "covariate_mode", "cell_type", "cell_type_col",
          # Replication counts
          "n_pos_sig_datasets", "pos_sig_datasets",
          "n_neg_sig_datasets", "neg_sig_datasets",
          "n_pos_fdr05_datasets", "n_neg_fdr05_datasets",
          # Primary: Random-Effects Fisher's z + heterogeneity
          "fisher_RE_meta_r", "fisher_RE_r_CI_lower", "fisher_RE_r_CI_upper",
          "fisher_RE_p_value", "fisher_RE_BH_FDR", "fisher_RE_Z_score",
          "fisher_RE_z_mean", "fisher_RE_z_se",
          "het_Q", "het_Q_df", "het_Q_p_value", "het_I2_pct", "het_tau2",
          # Fixed-Effect Fisher's z
          "fisher_meta_r", "fisher_r_CI_lower", "fisher_r_CI_upper",
          "fisher_p_value", "fisher_BH_FDR", "fisher_Z_score",
          "fisher_z_mean", "fisher_z_se",
          # Liptak-Stouffer Z-score
          "stouffer_p_value", "stouffer_BH_FDR", "stouffer_Z_score",
          # Spearman sensitivity
          "spearman_RE_meta_rho", "spearman_RE_Z_score",
          "spearman_RE_p_value", "spearman_RE_BH_FDR", "spearman_n_datasets",
          # Shared summaries
          "weighted_mean_pearson_r", "mean_pearson_r", "sd_pearson_r",
          "n_datasets", "n_datasets_fisher", "total_samples",
          "n_positive", "n_negative", "direction_consistency",
          "variance_method", "datasets"
        )
        other_cols <- sort(setdiff(names(meta_res), fixed_cols))
        data.table::setcolorder(meta_res, c(fixed_cols, other_cols))

        # Sort by primary Random-Effects Fisher p-value, breaking ties by |Z|
        meta_res <- meta_res[order(fisher_RE_p_value, -abs(fisher_RE_Z_score))]

        out_file <- file.path(
          pfx_out_dir,
          paste0(strat, "_meta_", pfx, "_correlation_predictor_", pred, ".csv")
        )
        data.table::fwrite(meta_res, out_file)

        n_sig_re <- sum(meta_res$fisher_RE_BH_FDR < 0.05, na.rm = TRUE)
        n_sig_fe <- sum(meta_res$fisher_BH_FDR    < 0.05, na.rm = TRUE)
        n_sig_st <- sum(meta_res$stouffer_BH_FDR  < 0.05, na.rm = TRUE)
        message(sprintf(
          "  Saved %s (Cell types: %d | Primary Fisher-RE FDR<0.05: %d | FE FDR<0.05: %d | Stouffer sens. FDR<0.05: %d)",
          basename(out_file), nrow(meta_res), n_sig_re, n_sig_fe, n_sig_st
        ))

        all_meta_results[[paste(strat, pfx, pred, sep = "|")]] <- meta_res
      }
    }
  }

  # --- Grand combined outputs and summaries ---
  if (length(all_meta_results) > 0L) {
    grand_combined <- data.table::rbindlist(all_meta_results, use.names = TRUE, fill = TRUE)

    for (strat in strata) {
      for (pfx in prefixes) {
        sub_data <- grand_combined[stratum == strat & prefix == pfx]
        if (nrow(sub_data) == 0L) next
        sub_dir <- file.path(mode_out_root, strat, pfx)
        dir.create(sub_dir, showWarnings = FALSE, recursive = TRUE)
        data.table::fwrite(
          sub_data,
          file.path(sub_dir, paste0(strat, "_meta_", pfx, "_correlation_all_predictors.csv"))
        )
      }
    }

    for (strat in strata) {
      st_data <- grand_combined[stratum == strat]
      if (nrow(st_data) == 0L) next
      st_dir <- file.path(mode_out_root, strat)
      dir.create(st_dir, showWarnings = FALSE, recursive = TRUE)
      data.table::fwrite(
        st_data,
        file.path(st_dir, paste0(strat, "_meta_ALL_prefixes_correlation_all_predictors.csv"))
      )
    }

    grand_file <- file.path(
      mode_out_root,
      "ALL_strata_ALL_prefixes_correlation_meta_all_predictors.csv"
    )
    data.table::fwrite(grand_combined, grand_file)
    message(sprintf("\n[%s] Grand combined CSV saved: %s", cov_mode, grand_file))

    summary_df <- grand_combined[, .(
      n_cell_types_tested        = .N,
      # Primary: Random-Effects Fisher's z
      fisher_RE_n_sig_FDR_0.05   = sum(is.finite(fisher_RE_BH_FDR) & fisher_RE_BH_FDR < 0.05),
      fisher_RE_n_sig_FDR_0.10   = sum(is.finite(fisher_RE_BH_FDR) & fisher_RE_BH_FDR < 0.10),
      fisher_RE_n_sig_FDR_0.25   = sum(is.finite(fisher_RE_BH_FDR) & fisher_RE_BH_FDR < 0.25),
      fisher_RE_n_pos_FDR_0.05   = sum(is.finite(fisher_RE_BH_FDR) & fisher_RE_BH_FDR < 0.05 & fisher_RE_meta_r > 0),
      fisher_RE_n_neg_FDR_0.05   = sum(is.finite(fisher_RE_BH_FDR) & fisher_RE_BH_FDR < 0.05 & fisher_RE_meta_r < 0),
      # Fixed-Effect Fisher's z
      fisher_n_sig_FDR_0.05      = sum(is.finite(fisher_BH_FDR) & fisher_BH_FDR < 0.05),
      fisher_n_sig_FDR_0.10      = sum(is.finite(fisher_BH_FDR) & fisher_BH_FDR < 0.10),
      fisher_n_sig_FDR_0.25      = sum(is.finite(fisher_BH_FDR) & fisher_BH_FDR < 0.25),
      fisher_n_pos_FDR_0.05      = sum(is.finite(fisher_BH_FDR) & fisher_BH_FDR < 0.05 & fisher_meta_r > 0),
      fisher_n_neg_FDR_0.05      = sum(is.finite(fisher_BH_FDR) & fisher_BH_FDR < 0.05 & fisher_meta_r < 0),
      # Liptak-Stouffer Z-score
      stouffer_n_sig_FDR_0.05    = sum(is.finite(stouffer_BH_FDR) & stouffer_BH_FDR < 0.05),
      stouffer_n_sig_FDR_0.10    = sum(is.finite(stouffer_BH_FDR) & stouffer_BH_FDR < 0.10),
      stouffer_n_sig_FDR_0.25    = sum(is.finite(stouffer_BH_FDR) & stouffer_BH_FDR < 0.25),
      stouffer_n_pos_FDR_0.05    = sum(is.finite(stouffer_BH_FDR) & stouffer_BH_FDR < 0.05 & stouffer_Z_score > 0),
      stouffer_n_neg_FDR_0.05    = sum(is.finite(stouffer_BH_FDR) & stouffer_BH_FDR < 0.05 & stouffer_Z_score < 0),
      # Spearman RE sensitivity
      spearman_RE_n_sig_FDR_0.05 = sum(is.finite(spearman_RE_BH_FDR) & spearman_RE_BH_FDR < 0.05),
      # Heterogeneity & cohort coverage
      median_het_I2_pct          = round(stats::median(het_I2_pct, na.rm = TRUE), 1),
      n_het_Q_p05                = sum(is.finite(het_Q_p_value) & het_Q_p_value < 0.05),
      mean_n_datasets            = round(mean(n_datasets), 1),
      mean_total_samples         = round(mean(total_samples, na.rm = TRUE), 0)
    ), by = .(stratum, prefix, predictor)]

    summary_file <- file.path(
      mode_out_root,
      "ALL_strata_ALL_prefixes_correlation_meta_summary.csv"
    )
    data.table::fwrite(summary_df, summary_file)
    message(sprintf("[%s] Summary CSV saved: %s", cov_mode, summary_file))

    for (strat in strata) {
      st_summary <- summary_df[stratum == strat]
      if (nrow(st_summary) == 0L) next
      data.table::fwrite(
        st_summary,
        file.path(mode_out_root, strat, paste0(strat, "_meta_correlation_summary.csv"))
      )
    }
  } else {
    message(sprintf("\n[%s] No meta-analysis results were generated.", cov_mode))
  }

  # --- Pan-Cancer Meta-Analysis of TP53_MUT vs TP53_WT Differences ---
  diff_input_file <- file.path(
    mode_in_dir, "TP53_MUT_vs_WT_diff",
    "ALL_datasets_ALL_prefixes_TP53_MUT_vs_WT_diff.csv"
  )

  if (file.exists(diff_input_file)) {
    message(sprintf("\n[%s] Running pan-cancer DerSimonian-Laird meta-analysis of TP53_MUT vs TP53_WT differences ...", cov_mode))
    diff_dt <- data.table::fread(diff_input_file)
    req_diff_cols <- c(
      "dataset", "prefix", "predictor", "cell_type", "cell_type_col",
      "fisher_z_diff", "fisher_var_diff", "delta_r"
    )

    if (all(req_diff_cols %in% names(diff_dt))) {
      diff_dt <- diff_dt[
        is.finite(as.numeric(fisher_z_diff)) &
        is.finite(as.numeric(fisher_var_diff)) &
        as.numeric(fisher_var_diff) > 0
      ]
      diff_dt <- unique(diff_dt, by = c("dataset", "prefix", "predictor", "cell_type_col"))

      if (nrow(diff_dt) > 0L) {
        diff_meta_dir <- file.path(mode_out_root, "TP53_MUT_vs_WT_diff_meta")
        dir.create(diff_meta_dir, recursive = TRUE, showWarnings = FALSE)

        diff_meta_list <- list()
        for (pfx in sort(unique(diff_dt$prefix))) {
          sub_d <- diff_dt[prefix == pfx]
          for (pred in unique(sub_d$predictor)) {
            pd <- sub_d[predictor == pred]
            dm <- pd[, {
              d_ord <- .SD[order(dataset)]
              dl    <- dl_meta_from_yi_vi(d_ord$fisher_z_diff, d_ord$fisher_var_diff)
              list(
                meta_RE_z_diff          = dl$mu_re,
                meta_RE_z_diff_CI_lower = dl$ci_re_lo,
                meta_RE_z_diff_CI_upper = dl$ci_re_hi,
                meta_RE_Z_score         = dl$z_re,
                meta_RE_p_value         = dl$p_re,
                het_Q                   = dl$het_Q,
                het_Q_df                = dl$het_Q_df,
                het_Q_p_value           = dl$het_Q_p,
                het_I2_pct              = dl$het_I2,
                het_tau2                = dl$het_tau2,
                meta_FE_z_diff          = dl$mu_fe,
                meta_FE_Z_score         = dl$z_fe,
                meta_FE_p_value         = dl$p_fe,
                mean_delta_r            = mean(d_ord$delta_r, na.rm = TRUE),
                n_datasets              = as.integer(nrow(d_ord)),
                n_higher_in_MUT         = as.integer(sum(d_ord$delta_r > 0, na.rm = TRUE)),
                n_higher_in_WT          = as.integer(sum(d_ord$delta_r < 0, na.rm = TRUE)),
                datasets                = paste(d_ord$dataset, collapse = "|")
              )
            }, by = .(cell_type, cell_type_col)]

            dm <- dm[n_datasets >= MIN_DATASETS]
            if (nrow(dm) == 0L) next

            dm[, `:=`(
              prefix          = pfx,
              predictor       = pred,
              covariate_mode  = cov_mode,
              meta_RE_BH_FDR  = NA_real_,
              meta_FE_BH_FDR  = NA_real_
            )]
            ok_r <- is.finite(dm$meta_RE_p_value)
            if (any(ok_r)) dm[ok_r, meta_RE_BH_FDR := stats::p.adjust(meta_RE_p_value, method = "BH")]
            ok_f <- is.finite(dm$meta_FE_p_value)
            if (any(ok_f)) dm[ok_f, meta_FE_BH_FDR := stats::p.adjust(meta_FE_p_value, method = "BH")]

            data.table::setcolorder(dm, c(
              "prefix", "predictor", "covariate_mode", "cell_type", "cell_type_col",
              "meta_RE_z_diff", "meta_RE_z_diff_CI_lower", "meta_RE_z_diff_CI_upper",
              "meta_RE_Z_score", "meta_RE_p_value", "meta_RE_BH_FDR",
              "het_Q", "het_Q_df", "het_Q_p_value", "het_I2_pct", "het_tau2",
              "meta_FE_z_diff", "meta_FE_Z_score", "meta_FE_p_value", "meta_FE_BH_FDR",
              "mean_delta_r", "n_datasets", "n_higher_in_MUT", "n_higher_in_WT", "datasets"
            ))
            dm <- dm[order(meta_RE_p_value, -abs(meta_RE_Z_score))]
            diff_meta_list[[paste(pfx, pred, sep = "|")]] <- dm
          }
        }

        if (length(diff_meta_list) > 0L) {
          diff_meta_all <- data.table::rbindlist(diff_meta_list, use.names = TRUE, fill = TRUE)
          for (pfx in sort(unique(diff_meta_all$prefix))) {
            data.table::fwrite(
              diff_meta_all[prefix == pfx],
              file.path(diff_meta_dir, paste0(pfx, "_meta_TP53_MUT_vs_WT_diff_all_predictors.csv"))
            )
          }
          data.table::fwrite(
            diff_meta_all,
            file.path(diff_meta_dir, "ALL_prefixes_meta_TP53_MUT_vs_WT_diff.csv")
          )
          diff_meta_sum <- diff_meta_all[, .(
            n_cell_types_tested   = .N,
            RE_n_sig_FDR_0.05     = sum(is.finite(meta_RE_BH_FDR) & meta_RE_BH_FDR < 0.05),
            RE_n_sig_FDR_0.10     = sum(is.finite(meta_RE_BH_FDR) & meta_RE_BH_FDR < 0.10),
            FE_n_sig_FDR_0.05     = sum(is.finite(meta_FE_BH_FDR) & meta_FE_BH_FDR < 0.05),
            median_het_I2_pct     = round(stats::median(het_I2_pct, na.rm = TRUE), 1)
          ), by = .(prefix, predictor)]
          data.table::fwrite(
            diff_meta_sum,
            file.path(diff_meta_dir, "ALL_prefixes_meta_TP53_MUT_vs_WT_diff_summary.csv")
          )
          message(sprintf(
            "[%s] Saved pan-cancer TP53_MUT vs TP53_WT diff meta-analysis (RE BH FDR < 0.05: %d)",
            cov_mode, sum(diff_meta_all$meta_RE_BH_FDR < 0.05, na.rm = TRUE)
          ))
        }
      }
    }
  }

  # --- Reproducibility record ---
  session_file <- file.path(mode_out_root, "sessionInfo.txt")
  writeLines(
    c(
      paste("Run date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
      paste("Project root:", BASE_DIR),
      paste("Covariate mode:", cov_mode),
      paste("Input directory:", mode_in_dir),
      paste("Output directory:", mode_out_root),
      sprintf("MIN_DATASETS = %d", MIN_DATASETS),
      "Primary method: Random-Effects Fisher's z (DerSimonian-Laird, exact 1/(df-1) variance) + Cochran Q/I^2/tau^2",
      "Sensitivity benchmarks: Fixed-Effect Fisher's z + Liptak-Stouffer Z (fixed-effect global null) + Spearman RE",
      "",
      utils::capture.output(utils::sessionInfo())
    ),
    session_file
  )
  invisible(NULL)
}

# ==============================================================================
# Section 4: Execute Pan-Cancer Meta-Analysis Across All Covariate Modes
# ==============================================================================

message("\n============================================================")
message("  CSN Subunits Protein Abundance vs Cell Type Pan-Cancer Meta-Analysis")
message("  Project root    : ", BASE_DIR)
message("  Base input dir  : ", INPUT_DIR)
message("  Base output dir : ", OUT_ROOT)
message("  Covariate modes : ", paste(COVARIATE_MODES, collapse = ", "))
message("  MIN_DATASETS    : ", MIN_DATASETS)
message("============================================================\n")

for (cov_mode in COVARIATE_MODES) {
  run_meta_for_covariate_mode(
    cov_mode       = cov_mode,
    base_input_dir = INPUT_DIR,
    base_out_root  = OUT_ROOT
  )
}

message("\n============================================================")
message("  All correlation meta-analyses completed successfully!")
message("  Base output directory: ", OUT_ROOT)
message("  Covariate modes run  : ", paste(COVARIATE_MODES, collapse = ", "))
message("============================================================\n")
