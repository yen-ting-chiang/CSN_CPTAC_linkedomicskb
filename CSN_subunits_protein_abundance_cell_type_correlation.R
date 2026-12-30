################################################################################
# CSN Subunits Protein vs Immune/Stromal Deconvolution Partial Correlation
#
# Input : CPTAC tumor proteomics, CIBERSORT/ESTIMATE/xCell scores, clinical metadata, and TP53 status (10 cohorts).
# Method: Exact FWL partial Pearson and Spearman correlations in dual covariate modes (PurityAdj: Sex+Age+Purity; NoPurity: Sex+Age).
# Output: Per-cohort correlation CSV tables, TP53 MUT-vs-WT comparisons, and imputation/PCA logs.
################################################################################

# ==============================================================================
# Section 0: Package Verification and Loading
# ==============================================================================

required_cran <- c("data.table")
required_bioc <- c("AnnotationDbi", "org.Hs.eg.db")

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
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(data.table)
})

# ==============================================================================
# Section 1: Portable Path Resolution and Global Configuration
# ==============================================================================

#' Resolve project root directory portably across macOS, Windows, and Linux
resolve_base_path <- function() {
  sentinel <- file.path(
    "BRCA",
    "BRCA_proteomics_gene_abundance_log2_reference_intensity_normalized_Tumor.txt"
  )

  # 1. Current working directory (e.g., opened via .Rproj or setwd())
  if (file.exists(file.path(getwd(), sentinel))) {
    return(normalizePath(getwd(), winslash = "/"))
  }

  # 2. Script directory when invoked via `Rscript CSN_subunits_...R`
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0L) {
    script_dir <- dirname(sub("^--file=", "", file_arg[1]))
    if (file.exists(file.path(script_dir, sentinel))) {
      return(normalizePath(script_dir, winslash = "/"))
    }
  }

  # 3. Active source editor directory when sourced interactively in RStudio
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    ctx_path <- tryCatch(rstudioapi::getSourceEditorContext()$path,
                         error = function(e) "")
    if (nzchar(ctx_path)) {
      script_dir <- dirname(ctx_path)
      if (file.exists(file.path(script_dir, sentinel))) {
        return(normalizePath(script_dir, winslash = "/"))
      }
    }
  }

  stop(
    "Could not locate CPTAC proteomics directories relative to current working ",
    "directory (", getwd(), "). Please open CSN_CPTAC_linkedomicskb.Rproj ",
    "or setwd() to the project root before running this script.",
    call. = FALSE
  )
}

BASE_DIR <- resolve_base_path()
OUT_ROOT <- file.path(BASE_DIR, "CSN_subunits_protein_abundance_cell_type_correlation")
TP53_DIR <- file.path(BASE_DIR, "TP53_mutation_classification")
dir.create(OUT_ROOT, showWarnings = FALSE, recursive = TRUE)

DATASETS <- c(
  "BRCA", "CCRCC", "COAD", "GBM", "HNSCC",
  "LSCC", "LUAD", "OV", "PDAC", "UCEC"
)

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

# TP53 stratification strata (formal MUT vs WT comparison computed separately)
TP53_STRATA <- c("TP53_all", "TP53_MUT", "TP53_WT")

# Cohorts excluded from TP53 stratification (< 10 MUT or WT samples)
DS_SKIP_TP53_STRATIFICATION <- c("CCRCC", "LSCC", "OV")

# Cell type deconvolution score prefixes analyzed independently
CELL_TYPE_PREFIXES <- c("CIBERSORT", "ESTIMATE", "xCell")

# Covariate modes: PurityAdj (Sex, Age, WES_purity) and NoPurity (Sex, Age)
COVARIATE_MODES  <- c("PurityAdj", "NoPurity")
NO_PURITY_SUBDIR <- "NoPurity_SexAge_only"

# Filtering and modeling thresholds
MIN_SAMPLES_CORR          <- 10L  # min complete samples
MIN_NONZERO_SAMPLES       <- 5L   # min non-zero samples
MIN_NONZERO_PROP          <- 0.10 # min non-zero proportion
MIN_SAMPLES_PER_PREDICTOR <- 10L  # minimum valid observations per predictor
MIN_SAMPLES_PER_SUBUNIT   <- 10L  # min samples per subunit (PCA)
MIN_NONMISSING_PROP       <- 0.30 # min non-NA proportion for PCA
MIN_CSN_MEMBERS_FOR_PCA   <- 5L   # min CSN subunits for PCA

# Validate all required input files upfront
prot_paths <- setNames(
  file.path(
    BASE_DIR, DATASETS,
    paste0(DATASETS, "_proteomics_gene_abundance_log2_reference_intensity_normalized_Tumor.txt")
  ),
  DATASETS
)
meta_paths <- setNames(
  file.path(BASE_DIR, DATASETS, paste0(DATASETS, "_meta.txt")),
  DATASETS
)
pheno_paths <- setNames(
  file.path(BASE_DIR, DATASETS, paste0(DATASETS, "_phenotype.txt")),
  DATASETS
)
stratified_cohorts <- setdiff(DATASETS, DS_SKIP_TP53_STRATIFICATION)
tp53_paths <- setNames(
  file.path(TP53_DIR, paste0(stratified_cohorts, "_TP53_classification.csv")),
  stratified_cohorts
)

missing_inputs <- c(
  prot_paths[!file.exists(prot_paths)],
  meta_paths[!file.exists(meta_paths)],
  pheno_paths[!file.exists(pheno_paths)]
)
if (length(missing_inputs) > 0L) {
  stop(
    "Missing required CPTAC input file(s):\n  ",
    paste(missing_inputs, collapse = "\n  "),
    call. = FALSE
  )
}

missing_tp53 <- tp53_paths[!file.exists(tp53_paths)]
if (length(missing_tp53) > 0L) {
  stop(
    "Missing TP53 classification file(s):\n  ",
    paste(missing_tp53, collapse = "\n  "),
    "\nPlease run classify_TP53_mutation_for_linkedomicskb.R first.",
    call. = FALSE
  )
}

# ==============================================================================
# Section 2: Deterministic CSN Subunit Ensembl ID Verification
# ==============================================================================

message("[Mapping] Cross-verifying CSN subunit Ensembl IDs against canonical GRCh38 ...")

csn_ensembl_map <- suppressMessages(AnnotationDbi::select(
  org.Hs.eg.db,
  keys    = CSN_SUBUNITS,
  columns = c("SYMBOL", "ENSEMBL"),
  keytype = "SYMBOL"
))
csn_ensembl_map <- csn_ensembl_map[!is.na(csn_ensembl_map$ENSEMBL), , drop = FALSE]
csn_ensembl_map <- csn_ensembl_map[!duplicated(csn_ensembl_map$SYMBOL), , drop = FALSE]
symbol_to_ensembl <- setNames(csn_ensembl_map$ENSEMBL, csn_ensembl_map$SYMBOL)

for (sub in CSN_SUBUNITS) {
  mapped_ens <- unname(symbol_to_ensembl[sub])
  canon_ens  <- unname(CANONICAL_CSN_ENSEMBL[sub])
  if (is.na(mapped_ens)) {
    warning(sprintf("[Mapping] %s missing in org.Hs.eg.db; falling back to canonical %s",
                    sub, canon_ens))
    symbol_to_ensembl[sub] <- canon_ens
  } else if (!identical(mapped_ens, canon_ens)) {
    warning(sprintf("[Mapping] %s mapped to %s in org.Hs.eg.db (canonical: %s); using canonical",
                    sub, mapped_ens, canon_ens))
    symbol_to_ensembl[sub] <- canon_ens
  }
}
symbol_to_ensembl <- symbol_to_ensembl[CSN_SUBUNITS]

message(sprintf("[Mapping] Verified %d / %d CSN subunits against canonical GRCh38 Ensembl IDs",
                length(symbol_to_ensembl), length(CSN_SUBUNITS)))

# ==============================================================================
# Section 3: Helper Functions
# ==============================================================================

#' Clean string metadata placeholders to NA_character_
clean_char_field <- function(x) {
  x <- trimws(as.character(x))
  x[is.na(x) | x %in% c("", ".", "NA", "NaN", "nan", "Not Reported", "Unknown")] <- NA_character_
  x
}

#' Impute missing covariates per cohort/stratum (Sex: mode; Age/Purity: median)
impute_covariates <- function(cov_df, ds_id, stratum = "TP53_all") {
  n_total  <- nrow(cov_df)
  log_rows <- list()

  # 1. Sex: binary numeric (Female = 0, Male = 1) -> mode imputation
  if ("sex" %in% names(cov_df)) {
    n_miss <- sum(is.na(cov_df$sex))
    if (n_miss > 0L && n_miss < n_total) {
      tbl      <- sort(table(cov_df$sex[!is.na(cov_df$sex)]), decreasing = TRUE)
      mode_num <- as.numeric(names(tbl)[1L])
      mode_lbl <- ifelse(mode_num == 0, "Female (0)", "Male (1)")
      cov_df$sex[is.na(cov_df$sex)] <- mode_num
      res_msg <- sprintf("Imputed %d / %d missing Sex values with mode = %s",
                         n_miss, n_total, mode_lbl)
      imp_val <- mode_num
      imp_mth <- "mode"
    } else if (n_miss == n_total) {
      res_msg <- "All Sex values missing; column will be dropped"
      imp_val <- NA_real_
      imp_mth <- "dropped_all_missing"
    } else {
      res_msg <- sprintf("No missing Sex values (%d samples)", n_total)
      imp_val <- NA_real_
      imp_mth <- "none"
    }
    log_rows[["sex"]] <- data.frame(
      dataset           = ds_id,
      stratum           = stratum,
      covariate         = "sex",
      n_total           = n_total,
      n_missing         = n_miss,
      pct_missing       = round(n_miss / max(1L, n_total) * 100, 2),
      imputation_method = imp_mth,
      imputed_value     = imp_val,
      result            = res_msg,
      stringsAsFactors  = FALSE
    )
  }

  # 2. Age: continuous numeric -> median imputation
  if ("age" %in% names(cov_df)) {
    n_miss <- sum(is.na(cov_df$age))
    if (n_miss > 0L && n_miss < n_total) {
      med_val <- stats::median(cov_df$age, na.rm = TRUE)
      cov_df$age[is.na(cov_df$age)] <- med_val
      res_msg <- sprintf("Imputed %d / %d missing Age values with median = %.1f",
                         n_miss, n_total, med_val)
      imp_val <- round(med_val, 4)
      imp_mth <- "median"
    } else if (n_miss == n_total) {
      res_msg <- "All Age values missing; column will be dropped"
      imp_val <- NA_real_
      imp_mth <- "dropped_all_missing"
    } else {
      res_msg <- sprintf("No missing Age values (%d samples)", n_total)
      imp_val <- NA_real_
      imp_mth <- "none"
    }
    log_rows[["age"]] <- data.frame(
      dataset           = ds_id,
      stratum           = stratum,
      covariate         = "age",
      n_total           = n_total,
      n_missing         = n_miss,
      pct_missing       = round(n_miss / max(1L, n_total) * 100, 2),
      imputation_method = imp_mth,
      imputed_value     = imp_val,
      result            = res_msg,
      stringsAsFactors  = FALSE
    )
  }

  # 3. Tumor purity (WES_purity): continuous numeric -> median imputation
  if ("purity" %in% names(cov_df)) {
    n_miss <- sum(is.na(cov_df$purity))
    if (n_miss > 0L && n_miss < n_total) {
      med_val <- stats::median(cov_df$purity, na.rm = TRUE)
      cov_df$purity[is.na(cov_df$purity)] <- med_val
      res_msg <- sprintf("Imputed %d / %d missing WES_purity values with median = %.4f",
                         n_miss, n_total, med_val)
      imp_val <- round(med_val, 4)
      imp_mth <- "median"
    } else if (n_miss == n_total) {
      res_msg <- "All WES_purity values missing; column will be dropped"
      imp_val <- NA_real_
      imp_mth <- "dropped_all_missing"
    } else {
      res_msg <- sprintf("No missing WES_purity values (%d samples)", n_total)
      imp_val <- NA_real_
      imp_mth <- "none"
    }
    log_rows[["purity"]] <- data.frame(
      dataset           = ds_id,
      stratum           = stratum,
      covariate         = "purity",
      n_total           = n_total,
      n_missing         = n_miss,
      pct_missing       = round(n_miss / max(1L, n_total) * 100, 2),
      imputation_method = imp_mth,
      imputed_value     = imp_val,
      result            = res_msg,
      stringsAsFactors  = FALSE
    )
  }

  imp_table <- do.call(rbind, log_rows)
  rownames(imp_table) <- NULL

  list(imputed_df = cov_df, imputation_table = imp_table)
}

#' Read TP53 binary somatic classification and split sample IDs
get_tp53_sample_lists <- function(ds_id, tp53_dir = TP53_DIR) {
  tp53_file <- file.path(tp53_dir, paste0(ds_id, "_TP53_classification.csv"))
  if (!file.exists(tp53_file)) {
    message(sprintf("[TP53] %s: classification file not found: %s",
                    ds_id, basename(tp53_file)))
    return(NULL)
  }

  tp53_df <- data.table::fread(tp53_file, header = TRUE, check.names = FALSE)
  req_tp53_cols <- c("sample_id", "wt", "mt")
  if (!all(req_tp53_cols %in% names(tp53_df))) {
    stop(sprintf("TP53 classification file %s is missing required columns.",
                 basename(tp53_file)), call. = FALSE)
  }

  all_ids <- as.character(tp53_df$sample_id)
  mut_ids <- as.character(tp53_df$sample_id[tp53_df$mt == 1L])
  wt_ids  <- as.character(tp53_df$sample_id[tp53_df$wt == 1L])

  message(sprintf("[TP53] %s: Total=%d, TP53_MUT=%d, TP53_WT=%d",
                  ds_id, length(all_ids), length(mut_ids), length(wt_ids)))

  list(
    TP53_all = all_ids,
    TP53_MUT = mut_ids,
    TP53_WT  = wt_ids
  )
}

#' Compute CSN_SCORE (PCA PC1 of z-scored CSN subunits with COPS7A/7B combined)
build_csn_score <- function(mat0,
                            subunits            = CSN_SUBUNITS,
                            combine_7AB         = TRUE,
                            min_members         = MIN_CSN_MEMBERS_FOR_PCA,
                            min_samples_pca     = MIN_SAMPLES_PER_PREDICTOR,
                            min_samples_subunit = MIN_SAMPLES_PER_SUBUNIT,
                            min_prop_subunit    = MIN_NONMISSING_PROP) {
  sam_names <- colnames(mat0)
  s_na      <- setNames(rep(NA_real_, ncol(mat0)), sam_names)
  present   <- intersect(subunits, rownames(mat0))

  empty_diag <- data.frame(
    n_samples_input        = ncol(mat0),
    n_samples_scored       = 0L,
    n_subunits_present     = length(present),
    n_subunits_used        = 0L,
    subunits_used          = NA_character_,
    subunits_excluded      = paste(present, collapse = ";"),
    n_pca_features         = 0L,
    pc1_var_explained_pct  = NA_real_,
    pc2_var_explained_pct  = NA_real_,
    pc1_raw_sd             = NA_real_,
    pc1_loadings           = NA_character_,
    stringsAsFactors       = FALSE
  )

  if (length(present) < min_members || ncol(mat0) < min_samples_pca) {
    return(list(score = s_na, diagnostics = empty_diag))
  }

  # Exclude severely sparse or zero-variance subunits before PCA
  sub_mat <- as.matrix(mat0[present, , drop = FALSE])
  storage.mode(sub_mat) <- "double"
  sub_mat[!is.finite(sub_mat)] <- NA_real_

  sub_thresh <- max(min_samples_subunit, ceiling(ncol(sub_mat) * min_prop_subunit))
  n_fin_sub  <- rowSums(is.finite(sub_mat))
  sub_sd     <- apply(sub_mat, 1, stats::sd, na.rm = TRUE)
  keep_sub   <- (n_fin_sub >= sub_thresh) & is.finite(sub_sd) & (sub_sd > 0)

  used_sub     <- present[keep_sub]
  excluded_sub <- setdiff(present, used_sub)

  if (length(used_sub) < min_members) {
    empty_diag$subunits_excluded <- paste(excluded_sub, collapse = ";")
    return(list(score = s_na, diagnostics = empty_diag))
  }

  # Require each sample to have >= min_members finite subunits among used_sub
  enough_sam <- colSums(is.finite(sub_mat[used_sub, , drop = FALSE])) >= min_members
  keep_sam   <- sam_names[enough_sam]

  if (length(keep_sam) < min_samples_pca) {
    empty_diag$n_subunits_used   <- length(used_sub)
    empty_diag$subunits_used     <- paste(used_sub, collapse = ";")
    empty_diag$subunits_excluded <- paste(excluded_sub, collapse = ";")
    return(list(score = s_na, diagnostics = empty_diag))
  }

  # Cross-sample z-score on keep_sam (sporadic NAs imputed to mean z = 0)
  sub_mat_sam <- sub_mat[used_sub, keep_sam, drop = FALSE]
  get_z <- function(v) {
    mu  <- mean(v[is.finite(v)])
    sdv <- stats::sd(v[is.finite(v)])
    if (!is.finite(sdv) || sdv == 0) return(rep(0, length(v)))
    v[!is.finite(v)] <- mu
    (v - mu) / sdv
  }

  X <- do.call(rbind, lapply(seq_len(nrow(sub_mat_sam)), function(i) get_z(sub_mat_sam[i, ])))
  rownames(X) <- used_sub
  colnames(X) <- keep_sam

  # Combine COPS7A and COPS7B into standardized COPS7* for PCA
  if (combine_7AB && all(c("COPS7A", "COPS7B") %in% rownames(X))) {
    Z7  <- colMeans(X[c("COPS7A", "COPS7B"), , drop = FALSE], na.rm = TRUE)
    sd7 <- stats::sd(Z7, na.rm = TRUE)
    if (is.finite(sd7) && sd7 > 0) {
      Z7 <- (Z7 - mean(Z7, na.rm = TRUE)) / sd7
    }
    X <- rbind(
      X[setdiff(rownames(X), c("COPS7A", "COPS7B")), , drop = FALSE],
      "COPS7*" = Z7
    )
  }

  pc <- tryCatch(
    stats::prcomp(t(X), center = TRUE, scale. = FALSE),
    error = function(e) NULL
  )
  if (is.null(pc)) {
    return(list(score = s_na, diagnostics = empty_diag))
  }

  sc       <- pc$x[, 1]
  loadings <- pc$rotation[, 1]

  # Orient PC1 positively with mean subunit z-score
  ref_mean <- colMeans(X, na.rm = TRUE)
  rr <- suppressWarnings(stats::cor(sc, ref_mean, use = "pairwise.complete.obs"))
  if (is.finite(rr) && rr < 0) {
    sc       <- -sc
    loadings <- -loadings
  }

  # Standardize CSN_SCORE to mean 0, SD 1 across the cohort
  sc_raw_sd <- stats::sd(sc, na.rm = TRUE)
  if (is.finite(sc_raw_sd) && sc_raw_sd > 0) {
    sc <- (sc - mean(sc, na.rm = TRUE)) / sc_raw_sd
  }

  s_out <- s_na
  s_out[keep_sam] <- as.numeric(sc)

  var_prop <- (pc$sdev^2) / sum(pc$sdev^2)
  pc1_pct  <- round(100 * var_prop[1], 2)
  pc2_pct  <- if (length(var_prop) >= 2L) round(100 * var_prop[2], 2) else NA_real_
  load_str <- paste(sprintf("%s=%.3f", names(loadings), unname(loadings)), collapse = "; ")

  diag_df <- data.frame(
    n_samples_input        = ncol(mat0),
    n_samples_scored       = length(keep_sam),
    n_subunits_present     = length(present),
    n_subunits_used        = length(used_sub),
    subunits_used          = paste(used_sub, collapse = ";"),
    subunits_excluded      = if (length(excluded_sub) > 0L) paste(excluded_sub, collapse = ";") else "",
    n_pca_features         = nrow(X),
    pc1_var_explained_pct  = pc1_pct,
    pc2_var_explained_pct  = pc2_pct,
    pc1_raw_sd             = round(sc_raw_sd, 4),
    pc1_loadings           = load_str,
    stringsAsFactors       = FALSE
  )

  list(score = s_out, diagnostics = diag_df)
}

#' Exact FWL partial Pearson correlation and rank-based partial Spearman sensitivity
partial_cor_test <- function(x,
                             y,
                             cov_mat          = NULL,
                             min_n            = MIN_SAMPLES_CORR,
                             min_nonzero_n    = MIN_NONZERO_SAMPLES,
                             min_nonzero_prop = MIN_NONZERO_PROP) {
  empty_res <- function(n_val = 0L, nz_val = 0L) {
    list(
      estimate     = NA_real_,
      r_ci_lower   = NA_real_,
      r_ci_upper   = NA_real_,
      statistic    = NA_real_,
      p.value      = NA_real_,
      spearman_rho = NA_real_,
      spearman_t   = NA_real_,
      spearman_p   = NA_real_,
      n            = as.integer(n_val),
      n_nonzero    = as.integer(nz_val),
      k            = NA_integer_,
      df           = NA_integer_,
      cov_used     = NA_character_
    )
  }

  # Complete finite cases across x, y, and covariates
  ok <- is.finite(x) & is.finite(y)
  if (!is.null(cov_mat) && ncol(cov_mat) > 0L) {
    ok_cov <- apply(cov_mat, 1L, function(row) all(is.finite(row)))
    ok <- ok & ok_cov
  }
  n <- as.integer(sum(ok))
  if (n == 0L) return(empty_res(0L, 0L))

  x_use     <- as.numeric(x[ok])
  y_use     <- as.numeric(y[ok])
  n_nonzero <- as.integer(sum(y_use != 0))
  if (n < min_n) return(empty_res(n, n_nonzero))

  # Skip severely zero-inflated deconvolution features
  min_nz_req <- max(as.integer(min_nonzero_n), as.integer(ceiling(n * min_nonzero_prop)))
  if (n_nonzero < min_nz_req) {
    return(empty_res(n, n_nonzero))
  }

  sd_x <- stats::sd(x_use)
  sd_y <- stats::sd(y_use)
  if (!is.finite(sd_x) || sd_x == 0 || !is.finite(sd_y) || sd_y == 0) {
    return(empty_res(n, n_nonzero))
  }

  # Retain non-constant covariates on complete-case subset
  cov_use <- NULL
  if (!is.null(cov_mat) && ncol(cov_mat) > 0L) {
    cov_df_sub <- as.data.frame(cov_mat[ok, , drop = FALSE], check.names = FALSE)
    is_const <- vapply(cov_df_sub, function(v) {
      vn <- as.numeric(v)
      !is.finite(stats::var(vn)) || stats::var(vn) == 0
    }, logical(1))
    if (any(!is_const)) {
      cov_use <- cov_df_sub[, !is_const, drop = FALSE]
    }
  }

  # --- Primary: Exact partial Pearson correlation ---
  tol <- 1e-12
  if (!is.null(cov_use) && ncol(cov_use) > 0L) {
    des   <- stats::model.matrix(~ 1 + ., data = cov_use)
    fit_x <- stats::lm.fit(x = des, y = x_use)
    fit_y <- stats::lm.fit(x = des, y = y_use)
    k     <- as.integer(fit_x$rank - 1L)
    rx    <- fit_x$residuals
    ry    <- fit_y$residuals
    cov_used_str <- paste(names(cov_use), collapse = ";")
  } else {
    k     <- 0L
    rx    <- x_use - mean(x_use)
    ry    <- y_use - mean(y_use)
    cov_used_str <- "none"
  }

  df <- as.integer(n - 2L - k)
  if (df < 1L) return(empty_res(n, n_nonzero))

  sd_rx <- stats::sd(rx)
  sd_ry <- stats::sd(ry)
  if (!is.finite(sd_rx) || sd_rx <= tol * sd_x ||
      !is.finite(sd_ry) || sd_ry <= tol * sd_y) {
    return(empty_res(n, n_nonzero))
  }

  r <- suppressWarnings(stats::cor(rx, ry, method = "pearson"))
  if (!is.finite(r)) return(empty_res(n, n_nonzero))
  r <- max(-1, min(1, r))

  if (abs(r) >= 1) {
    t_stat <- sign(r) * Inf
    p_val  <- 0
  } else {
    t_stat <- r * sqrt(df / (1 - r^2))
    p_val  <- 2 * stats::pt(abs(t_stat), df = df, lower.tail = FALSE)
  }

  # 95% confidence interval via Fisher's z (exact partial variance 1 / (df - 1))
  if (df > 1L && abs(r) < 1) {
    z_val  <- atanh(r)
    z_se   <- 1 / sqrt(df - 1)
    z_crit <- stats::qnorm(0.975)
    ci_lo  <- tanh(z_val - z_crit * z_se)
    ci_hi  <- tanh(z_val + z_crit * z_se)
  } else {
    ci_lo <- NA_real_
    ci_hi <- NA_real_
  }

  # --- Sensitivity: Rank-based partial Spearman correlation ---
  sp_rho <- NA_real_
  sp_t   <- NA_real_
  sp_p   <- NA_real_

  x_rk <- rank(x_use, ties.method = "average")
  y_rk <- rank(y_use, ties.method = "average")
  sd_xrk <- stats::sd(x_rk)
  sd_yrk <- stats::sd(y_rk)

  if (is.finite(sd_xrk) && sd_xrk > 0 && is.finite(sd_yrk) && sd_yrk > 0) {
    if (!is.null(cov_use) && ncol(cov_use) > 0L) {
      cov_rk <- as.data.frame(
        lapply(cov_use, function(v) rank(as.numeric(v), ties.method = "average")),
        check.names = FALSE
      )
      des_rk <- stats::model.matrix(~ 1 + ., data = cov_rk)
      fit_rx <- stats::lm.fit(x = des_rk, y = x_rk)
      fit_ry <- stats::lm.fit(x = des_rk, y = y_rk)
      k_sp   <- as.integer(fit_rx$rank - 1L)
      rx_sp  <- fit_rx$residuals
      ry_sp  <- fit_ry$residuals
    } else {
      k_sp  <- 0L
      rx_sp <- x_rk - mean(x_rk)
      ry_sp <- y_rk - mean(y_rk)
    }

    df_sp <- as.integer(n - 2L - k_sp)
    sd_rx_sp <- stats::sd(rx_sp)
    sd_ry_sp <- stats::sd(ry_sp)

    if (df_sp >= 1L &&
        is.finite(sd_rx_sp) && sd_rx_sp > tol * sd_xrk &&
        is.finite(sd_ry_sp) && sd_ry_sp > tol * sd_yrk) {
      rho_val <- suppressWarnings(stats::cor(rx_sp, ry_sp, method = "pearson"))
      if (is.finite(rho_val)) {
        sp_rho <- max(-1, min(1, rho_val))
        if (abs(sp_rho) >= 1) {
          sp_t <- sign(sp_rho) * Inf
          sp_p <- 0
        } else {
          sp_t <- sp_rho * sqrt(df_sp / (1 - sp_rho^2))
          sp_p <- 2 * stats::pt(abs(sp_t), df = df_sp, lower.tail = FALSE)
        }
      }
    }
  }

  list(
    estimate     = r,
    r_ci_lower   = ci_lo,
    r_ci_upper   = ci_hi,
    statistic    = t_stat,
    p.value      = p_val,
    spearman_rho = sp_rho,
    spearman_t   = sp_t,
    spearman_p   = sp_p,
    n            = n,
    n_nonzero    = n_nonzero,
    k            = k,
    df           = df,
    cov_used     = cov_used_str
  )
}

#' Fisher r-to-z test comparing TP53_MUT vs TP53_WT partial correlations
compare_tp53_mut_vs_wt <- function(grand_dt) {
  mut_dt <- grand_dt[stratum == "TP53_MUT"]
  wt_dt  <- grand_dt[stratum == "TP53_WT"]

  if (nrow(mut_dt) == 0L || nrow(wt_dt) == 0L) return(NULL)

  keep_cols <- c(
    "dataset", "prefix", "predictor", "cell_type", "cell_type_col",
    "pearson_r", "p_value", "BH_FDR", "n_samples", "n_covariates", "df"
  )
  m_sub <- mut_dt[, ..keep_cols]
  w_sub <- wt_dt[,  ..keep_cols]

  merged <- merge(
    m_sub, w_sub,
    by       = c("dataset", "prefix", "predictor", "cell_type", "cell_type_col"),
    suffixes = c("_MUT", "_WT")
  )
  if (nrow(merged) == 0L) return(NULL)

  valid <- is.finite(merged$pearson_r_MUT) & is.finite(merged$pearson_r_WT) &
    is.finite(merged$df_MUT) & is.finite(merged$df_WT) &
    (merged$df_MUT > 1L) & (merged$df_WT > 1L)

  merged[, `:=`(
    delta_r         = pearson_r_MUT - pearson_r_WT,
    fisher_z_MUT    = NA_real_,
    fisher_z_WT     = NA_real_,
    fisher_z_diff   = NA_real_,
    fisher_var_diff = NA_real_,
    fisher_se_diff  = NA_real_,
    fisher_Z_diff   = NA_real_,
    p_value_diff    = NA_real_,
    BH_FDR_diff     = NA_real_
  )]

  if (any(valid)) {
    r_m <- pmin(pmax(merged$pearson_r_MUT[valid], -0.9999999), 0.9999999)
    r_w <- pmin(pmax(merged$pearson_r_WT[valid],  -0.9999999), 0.9999999)
    z_m <- atanh(r_m)
    z_w <- atanh(r_w)
    v_m <- 1 / (merged$df_MUT[valid] - 1)
    v_w <- 1 / (merged$df_WT[valid]  - 1)
    v_d <- v_m + v_w
    se_d <- sqrt(v_d)
    zd   <- z_m - z_w
    Z_st <- zd / se_d
    p_d  <- 2 * stats::pnorm(abs(Z_st), lower.tail = FALSE)

    merged[valid, `:=`(
      fisher_z_MUT    = z_m,
      fisher_z_WT     = z_w,
      fisher_z_diff   = zd,
      fisher_var_diff = v_d,
      fisher_se_diff  = se_d,
      fisher_Z_diff   = Z_st,
      p_value_diff    = p_d
    )]
  }

  # Apply BH FDR within each (dataset, prefix, predictor) across valid cell types
  merged[, BH_FDR_diff := {
    out <- rep(NA_real_, .N)
    ok_p <- is.finite(p_value_diff)
    if (any(ok_p)) out[ok_p] <- stats::p.adjust(p_value_diff[ok_p], method = "BH")
    out
  }, by = .(dataset, prefix, predictor)]

  merged <- merged[order(dataset, prefix, predictor, p_value_diff)]
  merged
}

# ==============================================================================
# Section 4: Cohort-Level Loader & Stratum Runner (Reads Each Cohort Once)
# ==============================================================================

#' Load proteomics, clinical metadata, and phenotype tables once per cohort
load_cohort_data <- function(ds_id,
                             base_dir = BASE_DIR,
                             subunits = CSN_SUBUNITS,
                             sym2ens  = symbol_to_ensembl) {
  ds_dir <- file.path(base_dir, ds_id)

  # 1. Proteomics matrix (genes x samples)
  prot_file <- prot_paths[[ds_id]]
  prot_dt   <- data.table::fread(prot_file, header = TRUE, check.names = FALSE)
  idx_col   <- names(prot_dt)[1L]
  ensembl_ids_raw  <- as.character(prot_dt[[idx_col]])
  ensembl_ids_base <- sub("\\.[0-9]+$", "", ensembl_ids_raw)
  all_sample_ids   <- setdiff(names(prot_dt), idx_col)

  # Extract only CSN subunit rows needed for predictors & CSN_SCORE
  csn_row_idx <- integer(0)
  for (sub in subunits) {
    ens_id <- unname(sym2ens[sub])
    if (is.na(ens_id)) next
    hit <- which(ensembl_ids_base == ens_id)
    if (length(hit) > 0L) {
      csn_row_idx[sub] <- hit[1L]
    } else {
      message(sprintf("[%s] CSN subunit %s (%s): not found in proteomics data",
                      ds_id, sub, ens_id))
    }
  }

  if (length(csn_row_idx) == 0L) {
    warning(sprintf("[%s] No CSN subunits found in proteomics data.", ds_id))
    return(NULL)
  }

  csn_mat <- as.matrix(prot_dt[unname(csn_row_idx), ..all_sample_ids])
  rownames(csn_mat) <- names(csn_row_idx)
  colnames(csn_mat) <- all_sample_ids
  storage.mode(csn_mat) <- "double"

  # 2. Clinical metadata (Sex, Age)
  meta_dt <- data.table::fread(meta_paths[[ds_id]], header = TRUE, check.names = FALSE)
  if (nrow(meta_dt) > 0L && identical(as.character(meta_dt[[1L]][1L]), "data_type")) {
    meta_dt <- meta_dt[-1L, ]
  }
  meta_id_col <- names(meta_dt)[1L]
  meta_df     <- as.data.frame(meta_dt, check.names = FALSE)
  rownames(meta_df) <- as.character(meta_df[[meta_id_col]])

  # 3. Phenotype & deconvolution matrix (WES_purity, CIBERSORT, ESTIMATE, xCell)
  pheno_dt     <- data.table::fread(pheno_paths[[ds_id]], header = TRUE, check.names = FALSE)
  pheno_id_col <- names(pheno_dt)[1L]
  pheno_df     <- as.data.frame(pheno_dt, check.names = FALSE)
  rownames(pheno_df) <- as.character(pheno_df[[pheno_id_col]])

  message(sprintf(
    "[%s] Loaded cohort: %d tumor samples | %d / %d CSN subunits (%s)",
    ds_id, length(all_sample_ids), nrow(csn_mat), length(subunits),
    paste(rownames(csn_mat), collapse = ", ")
  ))

  list(
    ds_id          = ds_id,
    all_sample_ids = all_sample_ids,
    csn_mat        = csn_mat,
    meta_df        = meta_df,
    pheno_df       = pheno_df
  )
}

#' Run partial correlations across prefixes for one cohort/stratum
run_correlation_one_stratum <- function(
    cohort_obj,
    stratum        = "TP53_all",
    sample_subset  = NULL,
    prefixes       = CELL_TYPE_PREFIXES,
    out_root       = OUT_ROOT,
    min_n          = MIN_SAMPLES_CORR,
    include_purity = TRUE,
    covariate_mode = if (isTRUE(include_purity)) "PurityAdj" else "NoPurity"
) {
  ds_id    <- cohort_obj$ds_id
  csn_mat  <- cohort_obj$csn_mat
  meta_df  <- cohort_obj$meta_df
  pheno_df <- cohort_obj$pheno_df

  all_sample_ids <- cohort_obj$all_sample_ids
  if (!is.null(sample_subset)) {
    sam_stratum <- intersect(sample_subset, all_sample_ids)
    if (length(sam_stratum) < min_n) {
      message(sprintf("[%s|%s] Only %d samples after TP53 subsetting (need >= %d); skipping.",
                      ds_id, stratum, length(sam_stratum), min_n))
      return(NULL)
    }
    csn_mat        <- csn_mat[, sam_stratum, drop = FALSE]
    all_sample_ids <- sam_stratum
  }

  message(sprintf("\n========== Processing: %s | %s (n = %d samples) ==========",
                  ds_id, stratum, length(all_sample_ids)))

  # --- 4a. Build and impute covariates ONCE per (cohort, stratum) -----------
  cov_df <- data.frame(row.names = all_sample_ids, check.names = FALSE)

  # Sex: numeric binary (Female = 0, Male = 1)
  if ("Sex" %in% names(meta_df)) {
    sex_raw <- clean_char_field(meta_df[all_sample_ids, "Sex"])
    sex_num <- rep(NA_real_, length(all_sample_ids))
    sex_num[tolower(sex_raw) %in% c("female", "f")] <- 0
    sex_num[tolower(sex_raw) %in% c("male",   "m")] <- 1
    cov_df$sex <- sex_num
  } else {
    message(sprintf("[%s|%s] Warning: 'Sex' column not found in meta.txt", ds_id, stratum))
    cov_df$sex <- NA_real_
  }

  # Age: continuous numeric
  if ("Age" %in% names(meta_df)) {
    cov_df$age <- suppressWarnings(as.numeric(clean_char_field(meta_df[all_sample_ids, "Age"])))
  } else {
    message(sprintf("[%s|%s] Warning: 'Age' column not found in meta.txt", ds_id, stratum))
    cov_df$age <- NA_real_
  }

  # WES_purity covariate (PurityAdj mode only)
  if (isTRUE(include_purity)) {
    if ("WES_purity" %in% names(pheno_df)) {
      cov_df$purity <- suppressWarnings(as.numeric(clean_char_field(pheno_df[all_sample_ids, "WES_purity"])))
    } else {
      message(sprintf("[%s|%s] Warning: 'WES_purity' column not found in phenotype.txt", ds_id, stratum))
      cov_df$purity <- NA_real_
    }
  }

  imp_res     <- impute_covariates(cov_df, ds_id = ds_id, stratum = stratum)
  cov_imputed <- imp_res$imputed_df
  imp_table   <- imp_res$imputation_table

  for (r_idx in seq_len(nrow(imp_table))) {
    message(sprintf("  [Covariate] %s: %s", imp_table$covariate[r_idx], imp_table$result[r_idx]))
  }

  # Drop all-NA or constant covariates at stratum level
  keep_cov <- vapply(cov_imputed, function(v) {
    fin <- v[is.finite(v)]
    length(fin) > 0L && length(unique(fin)) > 1L
  }, logical(1))
  dropped_cov <- names(cov_imputed)[!keep_cov]
  cov_use     <- cov_imputed[, keep_cov, drop = FALSE]

  if (length(dropped_cov) > 0L) {
    message(sprintf("  [Covariate] Dropped constant/all-NA covariates: %s",
                    paste(dropped_cov, collapse = ", ")))
  }
  cov_mat <- if (ncol(cov_use) > 0L) {
    m <- as.matrix(cov_use)
    storage.mode(m) <- "double"
    m
  } else {
    NULL
  }
  message(sprintf("  [Covariate] Retained baseline covariates: %s",
                  if (!is.null(cov_mat)) paste(colnames(cov_mat), collapse = ", ") else "none"))

  # --- 4b. Compute full-cohort CSN_SCORE and project to stratum -------------
  present_sub <- rownames(csn_mat)
  csn_res     <- build_csn_score(
    mat0                = cohort_obj$csn_mat,
    subunits            = present_sub,
    combine_7AB         = TRUE,
    min_members         = MIN_CSN_MEMBERS_FOR_PCA,
    min_samples_pca     = MIN_SAMPLES_PER_PREDICTOR,
    min_samples_subunit = MIN_SAMPLES_PER_SUBUNIT,
    min_prop_subunit    = MIN_NONMISSING_PROP
  )
  csn_score_vec   <- csn_res$score[all_sample_ids]
  names(csn_score_vec) <- all_sample_ids
  csn_score_valid <- sum(is.finite(csn_score_vec))
  pca_diag <- cbind(
    data.frame(
      dataset                     = ds_id,
      stratum                     = stratum,
      score_basis                 = "full_cohort_PCA_unitSD",
      n_samples_scored_in_stratum = as.integer(csn_score_valid),
      stringsAsFactors            = FALSE
    ),
    csn_res$diagnostics
  )

  message(sprintf(
    "  [CSN_SCORE] Full-cohort PCA (SD=1): %d / %d stratum samples | Subunits used (%d): %s | Excluded: %s | PC1=%.1f%%",
    csn_score_valid, length(csn_score_vec),
    pca_diag$n_subunits_used,
    ifelse(is.na(pca_diag$subunits_used), "none", pca_diag$subunits_used),
    ifelse(nzchar(pca_diag$subunits_excluded), pca_diag$subunits_excluded, "none"),
    ifelse(is.finite(pca_diag$pc1_var_explained_pct), pca_diag$pc1_var_explained_pct, NA_real_)
  ))

  # --- 4c. Build predictor list (skipping predictors with < min_n valid) ----
  predictor_list <- list()
  for (sub in present_sub) {
    v <- as.numeric(csn_mat[sub, ])
    names(v) <- all_sample_ids
    if (sum(is.finite(v)) >= MIN_SAMPLES_PER_PREDICTOR) {
      predictor_list[[sub]] <- v
    } else {
      message(sprintf("  [Predictor] Skipping %s (only %d / %d finite samples < %d)",
                      sub, sum(is.finite(v)), length(v), MIN_SAMPLES_PER_PREDICTOR))
    }
  }

  csn_score_available <- (csn_score_valid >= MIN_SAMPLES_PER_PREDICTOR)
  if (csn_score_available) {
    predictor_list[["CSN_SCORE"]] <- csn_score_vec
    for (sub in intersect(present_sub, names(predictor_list))) {
      predictor_list[[paste0("resid_", sub)]] <- predictor_list[[sub]]
    }
  } else {
    message(sprintf("  [Predictor] CSN_SCORE has < %d valid samples; skipping CSN_SCORE and resid_*.",
                    MIN_SAMPLES_PER_PREDICTOR))
  }

  if (length(predictor_list) == 0L) {
    message(sprintf("[%s|%s] No eligible predictors; skipping.", ds_id, stratum))
    return(list(results = NULL, imp_table = imp_table, pca_diag = pca_diag))
  }

  # --- 4d. Run partial correlations for each deconvolution prefix -----------
  stratum_results <- list()

  for (pfx in prefixes) {
    prefix_pattern <- paste0("^", pfx, "_")
    cell_type_cols <- grep(prefix_pattern, names(pheno_df), value = TRUE)

    if (length(cell_type_cols) == 0L) {
      message(sprintf("  [%s|%s|%s] No deconvolution columns found; skipping.",
                      ds_id, stratum, pfx))
      next
    }

    ds_out <- file.path(out_root, stratum, pfx, ds_id)
    dir.create(ds_out, recursive = TRUE, showWarnings = FALSE)

    # Build numeric cell-type matrix aligned to stratum sample IDs
    ct_mat <- matrix(
      NA_real_,
      nrow     = length(all_sample_ids),
      ncol     = length(cell_type_cols),
      dimnames = list(all_sample_ids, cell_type_cols)
    )
    for (ct_col in cell_type_cols) {
      ct_mat[, ct_col] <- suppressWarnings(as.numeric(pheno_df[all_sample_ids, ct_col]))
    }

    pfx_corr_results <- list()

    for (pred_name in names(predictor_list)) {
      is_resid <- startsWith(pred_name, "resid_")
      pred_vec <- predictor_list[[pred_name]]

      if (is_resid && csn_score_available) {
        if (!is.null(cov_mat)) {
          cov_mat_pred <- cbind(cov_mat, csn_score_cov = csn_score_vec[all_sample_ids])
        } else {
          cov_mat_pred <- matrix(
            csn_score_vec[all_sample_ids],
            ncol     = 1L,
            dimnames = list(all_sample_ids, "csn_score_cov")
          )
        }
      } else {
        cov_mat_pred <- cov_mat
      }

      corr_rows <- vector("list", length(cell_type_cols))
      for (j in seq_along(cell_type_cols)) {
        ct_col <- cell_type_cols[j]
        res    <- partial_cor_test(
          x       = pred_vec,
          y       = ct_mat[, ct_col],
          cov_mat = cov_mat_pred,
          min_n   = min_n
        )
        corr_rows[[j]] <- data.frame(
          dataset              = ds_id,
          stratum              = stratum,
          prefix               = pfx,
          predictor            = pred_name,
          cell_type            = sub(prefix_pattern, "", ct_col),
          cell_type_col        = ct_col,
          pearson_r            = res$estimate,
          r_CI_lower           = res$r_ci_lower,
          r_CI_upper           = res$r_ci_upper,
          t_statistic          = res$statistic,
          p_value              = res$p.value,
          BH_FDR               = NA_real_,
          spearman_rho         = res$spearman_rho,
          spearman_t_statistic = res$spearman_t,
          spearman_p_value     = res$spearman_p,
          spearman_BH_FDR      = NA_real_,
          n_samples            = res$n,
          n_nonzero            = res$n_nonzero,
          n_covariates         = res$k,
          df                   = res$df,
          covariates_used      = res$cov_used,
          covariate_mode       = covariate_mode,
          stringsAsFactors     = FALSE,
          check.names          = FALSE
        )
      }

      pred_result <- data.table::rbindlist(corr_rows, use.names = TRUE)

      # BH FDR correction per prefix (Pearson and Spearman)
      valid_p <- is.finite(pred_result$p_value)
      if (any(valid_p)) {
        pred_result[valid_p, BH_FDR := stats::p.adjust(p_value, method = "BH")]
      }
      valid_sp <- is.finite(pred_result$spearman_p_value)
      if (any(valid_sp)) {
        pred_result[valid_sp, spearman_BH_FDR := stats::p.adjust(spearman_p_value, method = "BH")]
      }

      pred_result <- pred_result[order(p_value, -abs(pearson_r))]

      per_pred_file <- file.path(
        ds_out,
        paste0(ds_id, "_", stratum, "_", pfx, "_correlation_predictor_", pred_name, ".csv")
      )
      data.table::fwrite(pred_result, per_pred_file)

      pfx_corr_results[[pred_name]] <- pred_result
    }

    if (length(pfx_corr_results) > 0L) {
      pfx_combined <- data.table::rbindlist(pfx_corr_results, use.names = TRUE)
      combined_file <- file.path(
        ds_out,
        paste0(ds_id, "_", stratum, "_", pfx, "_correlation_all_predictors.csv")
      )
      data.table::fwrite(pfx_combined, combined_file)

      n_sig_total <- sum(pfx_combined$BH_FDR < 0.05, na.rm = TRUE)
      message(sprintf(
        "  [%s|%s|%s] Completed %d predictors x %d cell types | Total Pearson BH FDR < 0.05: %d",
        ds_id, stratum, pfx, length(pfx_corr_results), length(cell_type_cols), n_sig_total
      ))
      stratum_results[[pfx]] <- pfx_combined
    }
  }

  list(
    results   = if (length(stratum_results) > 0L) data.table::rbindlist(stratum_results, use.names = TRUE) else NULL,
    imp_table = imp_table,
    pca_diag  = pca_diag
  )
}

# ==============================================================================
# Section 5: Run Across All Cohorts, TP53 Strata, and Covariate Modes
# ==============================================================================

message("\n============================================================")
message("  CSN Subunits Protein Abundance vs Cell Type Correlation")
message("  Project root    : ", BASE_DIR)
message("  Base output dir : ", OUT_ROOT)
message("  Prefixes        : ", paste(CELL_TYPE_PREFIXES, collapse = ", "))
message("  Covariate modes : ", paste(COVARIATE_MODES, collapse = ", "))
message("  Prevalence rule : n_nonzero >= max(", MIN_NONZERO_SAMPLES, ", ceiling(",
        sprintf("%.0f%%", 100 * MIN_NONZERO_PROP), " * n))")
message("  Methods         : Exact partial Pearson (primary) + partial Spearman (sensitivity)")
message("============================================================\n")

# Load each cohort once and cache in memory across covariate modes
cohort_cache <- list()
tp53_cache   <- list()
for (ds in DATASETS) {
  cohort_obj <- tryCatch(
    load_cohort_data(ds_id = ds),
    error = function(e) {
      message(sprintf("[%s] ERROR loading cohort data: %s", ds, conditionMessage(e)))
      NULL
    }
  )
  if (is.null(cohort_obj)) next
  cohort_cache[[ds]] <- cohort_obj
  if (!(ds %in% DS_SKIP_TP53_STRATIFICATION)) {
    tp53_cache[[ds]] <- get_tp53_sample_lists(ds)
  } else {
    message(sprintf("[%s] Skipping TP53 stratification (< 10 samples in MUT or WT).", ds))
  }
}

for (cov_mode in COVARIATE_MODES) {
  include_purity <- identical(cov_mode, "PurityAdj")
  mode_out_root  <- if (include_purity) OUT_ROOT else file.path(OUT_ROOT, NO_PURITY_SUBDIR)
  cov_desc       <- if (include_purity) {
    "Sex, Age, WES_purity (+ CSN_SCORE for resid_*)"
  } else {
    "Sex, Age only [no WES_purity] (+ CSN_SCORE for resid_*)"
  }
  dir.create(mode_out_root, showWarnings = FALSE, recursive = TRUE)

  message("\n############################################################")
  message(sprintf("  Covariate Mode : %s (%s)", cov_mode, cov_desc))
  message(sprintf("  Output Dir     : %s", mode_out_root))
  message("############################################################\n")

  all_results  <- list()
  all_imp_logs <- list()
  all_pca_diag <- list()

  for (ds in names(cohort_cache)) {
    cohort_obj <- cohort_cache[[ds]]

    if (ds %in% DS_SKIP_TP53_STRATIFICATION) {
      tp53_lists    <- NULL
      strata_to_run <- "TP53_all"
    } else {
      tp53_lists    <- tp53_cache[[ds]]
      strata_to_run <- TP53_STRATA
    }

    for (st in strata_to_run) {
      if (st == "TP53_all") {
        sample_sub <- NULL
      } else if (!is.null(tp53_lists)) {
        sample_sub <- tp53_lists[[st]]
        if (is.null(sample_sub) || length(sample_sub) == 0L) {
          message(sprintf("[%s|%s] No samples found; skipping.", ds, st))
          next
        }
      } else {
        message(sprintf("[%s|%s] TP53 classification unavailable; skipping.", ds, st))
        next
      }

      run_out <- tryCatch(
        run_correlation_one_stratum(
          cohort_obj     = cohort_obj,
          stratum        = st,
          sample_subset  = sample_sub,
          out_root       = mode_out_root,
          include_purity = include_purity,
          covariate_mode = cov_mode
        ),
        error = function(e) {
          message(sprintf("[%s|%s|%s] ERROR: %s", cov_mode, ds, st, conditionMessage(e)))
          NULL
        }
      )

      if (!is.null(run_out)) {
        key <- paste(ds, st, sep = "|")
        if (!is.null(run_out$results))   all_results[[key]]  <- run_out$results
        if (!is.null(run_out$imp_table)) all_imp_logs[[key]] <- run_out$imp_table
        if (!is.null(run_out$pca_diag))  all_pca_diag[[key]] <- run_out$pca_diag
      }
    }
  }

  # ============================================================================
  # Section 6: Grand Combined Outputs, Summaries, and TP53 MUT vs WT Comparison
  # ============================================================================

  if (length(all_results) > 0L) {
    grand_combined <- data.table::rbindlist(all_results, use.names = TRUE, fill = TRUE)

    # --- Per-stratum x per-prefix combined files ---
    for (st in TP53_STRATA) {
      for (pfx in CELL_TYPE_PREFIXES) {
        sub_data <- grand_combined[stratum == st & prefix == pfx]
        if (nrow(sub_data) == 0L) next
        sub_dir <- file.path(mode_out_root, st, pfx)
        dir.create(sub_dir, showWarnings = FALSE, recursive = TRUE)
        combined_csv <- file.path(
          sub_dir,
          paste0("ALL_datasets_", st, "_", pfx, "_correlation_all_predictors.csv")
        )
        data.table::fwrite(sub_data, combined_csv)
      }
    }

    # --- Per-stratum combined files (all prefixes) ---
    for (st in TP53_STRATA) {
      st_data <- grand_combined[stratum == st]
      if (nrow(st_data) == 0L) next
      st_dir <- file.path(mode_out_root, st)
      dir.create(st_dir, showWarnings = FALSE, recursive = TRUE)
      combined_csv <- file.path(
        st_dir,
        paste0("ALL_datasets_", st, "_ALL_prefixes_correlation_all_predictors.csv")
      )
      data.table::fwrite(st_data, combined_csv)
    }

    # --- Grand combined file ---
    grand_file <- file.path(
      mode_out_root,
      "ALL_datasets_ALL_strata_ALL_prefixes_correlation_all_predictors.csv"
    )
    data.table::fwrite(grand_combined, grand_file)
    message(sprintf("\n[%s] Grand combined CSV saved: %s", cov_mode, grand_file))

    # --- Accurate summary table (counts only genuinely tested cell types) ---
    summary_df <- grand_combined[, .(
      n_cell_types_total       = .N,
      n_cell_types_tested      = sum(is.finite(p_value)),
      n_samples_max            = if (any(is.finite(n_samples))) as.integer(max(n_samples, na.rm = TRUE)) else NA_integer_,
      n_samples_median         = if (any(is.finite(n_samples))) as.integer(round(stats::median(n_samples, na.rm = TRUE))) else NA_integer_,
      n_covariates_median      = if (any(is.finite(n_covariates))) as.integer(round(stats::median(n_covariates, na.rm = TRUE))) else NA_integer_,
      n_sig_FDR_0.05           = sum(is.finite(BH_FDR) & BH_FDR < 0.05),
      n_sig_FDR_0.10           = sum(is.finite(BH_FDR) & BH_FDR < 0.10),
      n_sig_FDR_0.25           = sum(is.finite(BH_FDR) & BH_FDR < 0.25),
      n_pos_FDR_0.05           = sum(is.finite(BH_FDR) & BH_FDR < 0.05 & pearson_r > 0),
      n_neg_FDR_0.05           = sum(is.finite(BH_FDR) & BH_FDR < 0.05 & pearson_r < 0),
      spearman_n_sig_FDR_0.05  = sum(is.finite(spearman_BH_FDR) & spearman_BH_FDR < 0.05),
      spearman_n_pos_FDR_0.05  = sum(is.finite(spearman_BH_FDR) & spearman_BH_FDR < 0.05 & spearman_rho > 0),
      spearman_n_neg_FDR_0.05  = sum(is.finite(spearman_BH_FDR) & spearman_BH_FDR < 0.05 & spearman_rho < 0)
    ), by = .(dataset, stratum, prefix, predictor)]

    summary_file <- file.path(
      mode_out_root,
      "ALL_datasets_ALL_strata_ALL_prefixes_correlation_summary.csv"
    )
    data.table::fwrite(summary_df, summary_file)
    message(sprintf("[%s] Summary CSV saved: %s", cov_mode, summary_file))

    for (st in TP53_STRATA) {
      st_summary <- summary_df[stratum == st]
      if (nrow(st_summary) == 0L) next
      st_summary_file <- file.path(
        mode_out_root, st,
        paste0("ALL_datasets_", st, "_correlation_summary.csv")
      )
      data.table::fwrite(st_summary, st_summary_file)
    }

    # --- Formal TP53_MUT vs TP53_WT Fisher r-to-z difference comparison ---
    message(sprintf("\n[%s] Running formal TP53_MUT vs TP53_WT Fisher r-to-z difference tests ...", cov_mode))
    tp53_diff_dt <- compare_tp53_mut_vs_wt(grand_combined)

    if (!is.null(tp53_diff_dt) && nrow(tp53_diff_dt) > 0L) {
      diff_root <- file.path(mode_out_root, "TP53_MUT_vs_WT_diff")
      dir.create(diff_root, recursive = TRUE, showWarnings = FALSE)

      for (pfx in unique(tp53_diff_dt$prefix)) {
        pfx_dir <- file.path(diff_root, pfx)
        dir.create(pfx_dir, recursive = TRUE, showWarnings = FALSE)
        for (ds in unique(tp53_diff_dt[prefix == pfx]$dataset)) {
          ds_diff <- tp53_diff_dt[prefix == pfx & dataset == ds]
          data.table::fwrite(
            ds_diff,
            file.path(pfx_dir, paste0(ds, "_", pfx, "_TP53_MUT_vs_WT_diff.csv"))
          )
        }
      }

      diff_grand_file <- file.path(
        diff_root, "ALL_datasets_ALL_prefixes_TP53_MUT_vs_WT_diff.csv"
      )
      data.table::fwrite(tp53_diff_dt, diff_grand_file)

      diff_summary <- tp53_diff_dt[, .(
        n_cell_types_compared   = sum(is.finite(p_value_diff)),
        n_sig_p_0.05            = sum(is.finite(p_value_diff) & p_value_diff < 0.05),
        n_sig_FDR_0.05          = sum(is.finite(BH_FDR_diff) & BH_FDR_diff < 0.05),
        n_sig_FDR_0.10          = sum(is.finite(BH_FDR_diff) & BH_FDR_diff < 0.10),
        n_higher_in_MUT_FDR05   = sum(is.finite(BH_FDR_diff) & BH_FDR_diff < 0.05 & delta_r > 0),
        n_higher_in_WT_FDR05    = sum(is.finite(BH_FDR_diff) & BH_FDR_diff < 0.05 & delta_r < 0)
      ), by = .(dataset, prefix, predictor)]

      data.table::fwrite(
        diff_summary,
        file.path(diff_root, "ALL_datasets_ALL_prefixes_TP53_MUT_vs_WT_diff_summary.csv")
      )
      message(sprintf(
        "[%s] TP53_MUT vs TP53_WT difference tests saved: %s (total BH FDR < 0.05: %d)",
        cov_mode, diff_grand_file, sum(tp53_diff_dt$BH_FDR_diff < 0.05, na.rm = TRUE)
      ))
    }
  }

  # ============================================================================
  # Section 7: Export Imputation and PCA Logs
  # ============================================================================

  if (length(all_imp_logs) > 0L) {
    combined_imp <- data.table::rbindlist(all_imp_logs, use.names = TRUE, fill = TRUE)
    imp_file <- file.path(mode_out_root, "ALL_datasets_ALL_strata_covariate_imputation_log.csv")
    data.table::fwrite(combined_imp, imp_file)
    message(sprintf("[%s] Covariate imputation audit log saved: %s", cov_mode, imp_file))
  }

  if (length(all_pca_diag) > 0L) {
    combined_pca <- data.table::rbindlist(all_pca_diag, use.names = TRUE, fill = TRUE)
    pca_file <- file.path(mode_out_root, "ALL_datasets_ALL_strata_CSN_SCORE_PCA_diagnostics.csv")
    data.table::fwrite(combined_pca, pca_file)
    message(sprintf("[%s] CSN_SCORE PCA diagnostics saved: %s", cov_mode, pca_file))
  }

  # ============================================================================
  # Section 8: Reproducibility Record
  # ============================================================================

  session_file <- file.path(mode_out_root, "sessionInfo.txt")
  writeLines(
    c(
      paste("Run date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
      paste("Project root:", BASE_DIR),
      paste("Covariate mode:", cov_mode, sprintf("(%s)", cov_desc)),
      paste("Output directory:", mode_out_root),
      sprintf(
        "MIN_SAMPLES_CORR = %d | MIN_NONZERO_SAMPLES = %d | MIN_NONZERO_PROP = %.2f | MIN_SAMPLES_PER_PREDICTOR = %d | MIN_NONMISSING_PROP = %.2f | MIN_CSN_MEMBERS_FOR_PCA = %d",
        MIN_SAMPLES_CORR, MIN_NONZERO_SAMPLES, MIN_NONZERO_PROP,
        MIN_SAMPLES_PER_PREDICTOR, MIN_NONMISSING_PROP, MIN_CSN_MEMBERS_FOR_PCA
      ),
      "Methods: Exact OLS FWL partial Pearson correlation + rank-based partial Spearman sensitivity + TP53_MUT vs TP53_WT Fisher r-to-z comparison",
      "",
      utils::capture.output(utils::sessionInfo())
    ),
    session_file
  )
}

message("\n============================================================")
message("  All cell-type correlation analyses completed successfully!")
message("  Base output directory: ", OUT_ROOT)
message("  Covariate modes run  : ", paste(COVARIATE_MODES, collapse = ", "))
message("============================================================\n")
