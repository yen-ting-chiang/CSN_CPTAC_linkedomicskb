################################################################################
# CSN Subunits vs TP53 Protein Abundance Correlation and Meta-Analysis
#
# Input : CPTAC tumor proteomics, clinical metadata, and TP53 status across 10 cohorts.
# Method: Compute covariate-adjusted partial correlations and pan-cancer random-effects Fisher-z meta-analysis across CSN predictors and TP53 strata.
# Output: Per-cohort/pan-cancer heatmaps (TIFF/PDF) and summary CSV/XLSX tables.
################################################################################

# ==============================================================================
# Section 0: Package Verification and Loading
# ==============================================================================

required_cran <- c("data.table", "ggplot2", "scales", "openxlsx")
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

# Load Bioconductor annotation packages first
suppressPackageStartupMessages({
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(data.table)
  library(ggplot2)
  library(scales)
  library(openxlsx)
  library(grid)
})

HAS_RAGG <- requireNamespace("ragg", quietly = TRUE)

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

  # 2. Script directory when invoked via `Rscript <script>.R`
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0L) {
    script_dir <- dirname(sub("^--file=", "", file_arg[1L]))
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
OUT_ROOT <- file.path(BASE_DIR, "CSN_subunits_protein_abundance_TP53_correlation_heatmap")
TP53_DIR <- file.path(BASE_DIR, "TP53_mutation_classification")

DIR_PER_DS   <- file.path(OUT_ROOT, "per_dataset_heatmaps")
DIR_META_HM  <- file.path(OUT_ROOT, "meta_analysis_heatmaps")
DIR_META_SEN <- file.path(DIR_META_HM, "sensitivity")
DIR_OVERVIEW <- file.path(OUT_ROOT, "cross_dataset_overview_heatmaps")
DIR_TABLES   <- file.path(OUT_ROOT, "tables")

invisible(lapply(
  c(OUT_ROOT, DIR_PER_DS, DIR_META_HM, DIR_META_SEN, DIR_OVERVIEW, DIR_TABLES),
  dir.create,
  recursive    = TRUE,
  showWarnings = FALSE
))

# All 10 CPTAC cohorts in alphabetical order
DATASETS <- sort(c(
  "BRCA", "CCRCC", "COAD", "GBM", "HNSCC",
  "LSCC", "LUAD", "OV", "PDAC", "UCEC"
))

# 10 human COP9 signalosome (CSN) subunits
CSN_SUBUNITS <- c(
  "GPS1", "COPS2", "COPS3", "COPS4", "COPS5",
  "COPS6", "COPS7A", "COPS7B", "COPS8", "COPS9"
)

# Canonical GRCh38 Ensembl Gene IDs for CSN subunits and TP53
CANONICAL_ENSEMBL <- c(
  TP53   = "ENSG00000141510",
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

# Canonical four TP53 strata (top-to-bottom order on heatmap y-axis)
TP53_STRATA <- c("TP53_all", "TP53_MUT", "TP53_WT", "TP53_interaction")

STRATUM_DISPLAY_LABELS <- c(
  TP53_all         = "TP53 protein (All)",
  TP53_MUT         = "TP53 protein (Mutant)",
  TP53_WT          = "TP53 protein (Wild-type)",
  TP53_interaction = "TP53 protein (Interaction)"
)

# Cohorts excluded from TP53 stratification (< 10 MUT or WT samples)
DS_SKIP_TP53_STRATIFICATION <- c("CCRCC", "LSCC", "OV")

# Predictor ordering and figure variants
RESID_SUBUNITS      <- paste0("resid_", CSN_SUBUNITS)
PRED_ORDER_ALL      <- c("CSN_SCORE", CSN_SUBUNITS, RESID_SUBUNITS)
PRED_ORDER_SUBUNITS <- c("CSN_SCORE", CSN_SUBUNITS)
PRED_ORDER_RESID    <- c("CSN_SCORE", RESID_SUBUNITS)

PRED_VARIANTS <- list(
  all = list(
    suffix = "",
    label  = NULL,
    preds  = PRED_ORDER_ALL
  ),
  subunits_only = list(
    suffix = "_subunits_only",
    label  = "CSN_SCORE & Subunits",
    preds  = PRED_ORDER_SUBUNITS
  ),
  resid_only = list(
    suffix = "_resid_only",
    label  = "CSN_SCORE & Residual Subunits",
    preds  = PRED_ORDER_RESID
  )
)

# ---- 1a. Statistical and Visualization Configuration -------------------------

# Sample-size and modeling thresholds
MIN_SAMPLES_CORR          <- 10L  # min complete samples
MIN_SAMPLES_PER_PREDICTOR <- 10L  # minimum valid observations per predictor
MIN_SAMPLES_PER_ARM       <- 10L  # min predictor samples per arm
MIN_TP53_PER_ARM          <- 5L   # min TP53 samples per arm
MIN_SAMPLES_PER_SUBUNIT   <- 10L  # min samples per subunit (PCA)
MIN_NONMISSING_PROP       <- 0.30 # min non-NA proportion for PCA
MIN_CSN_MEMBERS_FOR_PCA   <- 5L   # min CSN subunits for PCA
MIN_DF_RES                <- 3L   # min residual df
MIN_DATASETS_META         <- 3L   # min cohorts for meta-analysis

# BH FDR scope for heatmap asterisks ("per_stratum", "per_heatmap", or "global")
FDR_SCOPE      <- "per_stratum"
FDR_SIG_CUTOFF <- 0.05

# Heatmap aesthetics & output options
HM_COLORSET <- "BLUE_RED"  # Red = positive, Blue = negative, White = 0

HM_PALETTES <- list(
  BLUE_RED          = c(neg = "#2166AC", mid = "#FFFFFF", pos = "#B2182B"),
  BLUE_RED_CRIMSON  = c(neg = "#0B3C5D", mid = "#FAFAFA", pos = "#B80C09"),
  GSEA_DEFAULT      = c(neg = "#053061", mid = "#FFFFFF", pos = "#67001F"),
  BLUE_RED_BRIGHT   = c(neg = "#1F78B4", mid = "#FFFFFF", pos = "#E31A1C"),
  BLUE_RED_DEEP     = c(neg = "#08306B", mid = "#F7F7F7", pos = "#7F0000"),
  BLUE_RED_TWILIGHT = c(neg = "#2C7FB8", mid = "#EEEEEE", pos = "#D7301F")
)

# Symmetric colorbar limit (NULL = adaptive [0.30, 1.00]; numeric = fixed)
FIXED_COLOR_LIMIT_R <- NULL

# Per-dataset predictor retention (FALSE = drop unmeasured; TRUE = keep all 21)
KEEP_ALL_PREDICTOR_COLS <- FALSE

# Optional overview outputs
GENERATE_META_SENSITIVITY_HEATMAPS <- TRUE  # Fixed-Effect Fisher r & Liptak-Stouffer Z
GENERATE_CROSS_DATASET_OVERVIEW    <- TRUE  # Per-stratum Cohort x Predictor + Meta row

OUT_FORMATS <- c("TIFF", "PDF")
OUT_DPI     <- 600L

# ---- 1b. Validate Required Input Files ---------------------------------------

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
# Section 2: Deterministic Ensembl Gene ID Verification (CSN Subunits + TP53)
# ==============================================================================

message("[Mapping] Cross-verifying TP53 and CSN subunit Ensembl IDs against canonical GRCh38 ...")

target_symbols <- names(CANONICAL_ENSEMBL)
ens_map_df <- suppressMessages(AnnotationDbi::select(
  org.Hs.eg.db,
  keys    = target_symbols,
  columns = c("SYMBOL", "ENSEMBL"),
  keytype = "SYMBOL"
))
ens_map_df <- ens_map_df[!is.na(ens_map_df$ENSEMBL) & !is.na(ens_map_df$SYMBOL), , drop = FALSE]
ens_map_df <- ens_map_df[!duplicated(ens_map_df$SYMBOL), , drop = FALSE]
symbol_to_ensembl <- setNames(ens_map_df$ENSEMBL, ens_map_df$SYMBOL)

for (sym in target_symbols) {
  mapped_ens <- unname(symbol_to_ensembl[sym])
  canon_ens  <- unname(CANONICAL_ENSEMBL[sym])
  if (is.na(mapped_ens)) {
    warning(sprintf("[Mapping] %s missing in org.Hs.eg.db; falling back to canonical %s",
                    sym, canon_ens))
    symbol_to_ensembl[sym] <- canon_ens
  } else if (!identical(mapped_ens, canon_ens)) {
    warning(sprintf("[Mapping] %s mapped to %s in org.Hs.eg.db (canonical: %s); using canonical",
                    sym, mapped_ens, canon_ens))
    symbol_to_ensembl[sym] <- canon_ens
  }
}
symbol_to_ensembl <- symbol_to_ensembl[target_symbols]

message(sprintf("[Mapping] Verified %d / %d genes (TP53 + 10 CSN subunits) against canonical GRCh38 Ensembl IDs",
                length(symbol_to_ensembl), length(target_symbols)))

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
impute_covariates <- function(cov_df, ds_id, stratum_name = "TP53_all") {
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
      stratum           = stratum_name,
      covariate         = "sex",
      n_total           = as.integer(n_total),
      n_missing         = as.integer(n_miss),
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
      stratum           = stratum_name,
      covariate         = "age",
      n_total           = as.integer(n_total),
      n_missing         = as.integer(n_miss),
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
      stratum           = stratum_name,
      covariate         = "purity",
      n_total           = as.integer(n_total),
      n_missing         = as.integer(n_miss),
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
    n_samples_input        = as.integer(ncol(mat0)),
    n_samples_scored       = 0L,
    n_subunits_present     = as.integer(length(present)),
    n_subunits_used        = 0L,
    subunits_used          = NA_character_,
    subunits_excluded      = paste(present, collapse = ";"),
    n_pca_features         = 0L,
    pc1_var_explained_pct  = NA_real_,
    pc2_var_explained_pct  = NA_real_,
    pc1_loadings           = NA_character_,
    stringsAsFactors       = FALSE
  )

  if (length(present) < min_members || ncol(mat0) < min_samples_pca) {
    return(list(score = s_na, diagnostics = empty_diag))
  }

  sub_mat <- as.matrix(mat0[present, , drop = FALSE])
  storage.mode(sub_mat) <- "double"
  sub_mat[!is.finite(sub_mat)] <- NA_real_

  sub_thresh <- max(min_samples_subunit, ceiling(ncol(sub_mat) * min_prop_subunit))
  n_fin_sub  <- rowSums(is.finite(sub_mat))
  sub_sd     <- apply(sub_mat, 1L, stats::sd, na.rm = TRUE)
  keep_sub   <- (n_fin_sub >= sub_thresh) & is.finite(sub_sd) & (sub_sd > 0)

  used_sub     <- present[keep_sub]
  excluded_sub <- setdiff(present, used_sub)

  if (length(used_sub) < min_members) {
    empty_diag$subunits_excluded <- paste(excluded_sub, collapse = ";")
    return(list(score = s_na, diagnostics = empty_diag))
  }

  enough_sam <- colSums(is.finite(sub_mat[used_sub, , drop = FALSE])) >= min_members
  keep_sam   <- sam_names[enough_sam]

  if (length(keep_sam) < min_samples_pca) {
    empty_diag$n_subunits_used   <- as.integer(length(used_sub))
    empty_diag$subunits_used     <- paste(used_sub, collapse = ";")
    empty_diag$subunits_excluded <- paste(excluded_sub, collapse = ";")
    return(list(score = s_na, diagnostics = empty_diag))
  }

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

  # Combine mutually exclusive paralogs COPS7A and COPS7B into COPS7*
  if (combine_7AB && all(c("COPS7A", "COPS7B") %in% rownames(X))) {
    Z7 <- colMeans(X[c("COPS7A", "COPS7B"), , drop = FALSE], na.rm = TRUE)
    X  <- rbind(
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

  sc       <- pc$x[, 1L]
  loadings <- pc$rotation[, 1L]

  # Orient PC1 positively with mean subunit z-score
  ref_mean <- colMeans(X, na.rm = TRUE)
  rr <- suppressWarnings(stats::cor(sc, ref_mean, use = "pairwise.complete.obs"))
  if (is.finite(rr) && rr < 0) {
    sc       <- -sc
    loadings <- -loadings
  }

  s_out <- s_na
  s_out[keep_sam] <- as.numeric(sc)

  var_prop <- (pc$sdev^2) / sum(pc$sdev^2)
  pc1_pct  <- round(100 * var_prop[1L], 2)
  pc2_pct  <- if (length(var_prop) >= 2L) round(100 * var_prop[2L], 2) else NA_real_
  load_str <- paste(sprintf("%s=%.3f", names(loadings), unname(loadings)), collapse = "; ")

  diag_df <- data.frame(
    n_samples_input        = as.integer(ncol(mat0)),
    n_samples_scored       = as.integer(length(keep_sam)),
    n_subunits_present     = as.integer(length(present)),
    n_subunits_used        = as.integer(length(used_sub)),
    subunits_used          = paste(used_sub, collapse = ";"),
    subunits_excluded      = if (length(excluded_sub) > 0L) paste(excluded_sub, collapse = ";") else "",
    n_pca_features         = as.integer(nrow(X)),
    pc1_var_explained_pct  = pc1_pct,
    pc2_var_explained_pct  = pc2_pct,
    pc1_loadings           = load_str,
    stringsAsFactors       = FALSE
  )

  list(score = s_out, diagnostics = diag_df)
}

#' Exact FWL partial Pearson correlation, OLS slope/SE, t, p, and Fisher-z 95% CI
fwl_partial_cor_core <- function(x_target, y_resp, nuisance_mat = NULL,
                                 min_df = MIN_DF_RES) {
  empty_core <- list(
    r        = NA_real_,
    ci_lo    = NA_real_,
    ci_hi    = NA_real_,
    ols_beta = NA_real_,
    ols_se   = NA_real_,
    t_stat   = NA_real_,
    p_val    = NA_real_,
    k        = NA_integer_,
    df       = NA_integer_,
    ok       = FALSE
  )

  n <- length(x_target)
  if (n < 4L || length(y_resp) != n) return(empty_core)

  sd_x <- stats::sd(x_target)
  sd_y <- stats::sd(y_resp)
  if (!is.finite(sd_x) || sd_x <= 0 || !is.finite(sd_y) || sd_y <= 0) {
    return(empty_core)
  }

  # Drop constant columns from nuisance_mat before QR residualization
  z_use <- NULL
  if (!is.null(nuisance_mat) && ncol(nuisance_mat) > 0L) {
    keep_z <- apply(nuisance_mat, 2L, function(v) {
      vv <- stats::var(v)
      is.finite(vv) && vv > 0
    })
    if (any(keep_z)) {
      z_use <- nuisance_mat[, keep_z, drop = FALSE]
    }
  }

  tol <- 1e-12
  if (!is.null(z_use) && ncol(z_use) > 0L) {
    des   <- cbind("(Intercept)" = rep(1, n), z_use)
    fit_x <- stats::lm.fit(x = des, y = x_target)
    fit_y <- stats::lm.fit(x = des, y = y_resp)
    k     <- as.integer(fit_x$rank - 1L)
    rx    <- as.numeric(fit_x$residuals)
    ry    <- as.numeric(fit_y$residuals)
  } else {
    k  <- 0L
    rx <- x_target - mean(x_target)
    ry <- y_resp   - mean(y_resp)
  }

  df_res <- as.integer(n - 2L - k)
  if (df_res < min_df) return(empty_core)

  sd_rx <- stats::sd(rx)
  sd_ry <- stats::sd(ry)
  if (!is.finite(sd_rx) || sd_rx <= tol * sd_x ||
      !is.finite(sd_ry) || sd_ry <= tol * sd_y) {
    return(empty_core)
  }

  r <- suppressWarnings(stats::cor(rx, ry, method = "pearson"))
  if (!is.finite(r)) return(empty_core)
  r <- max(-1, min(1, r))

  # Exact OLS slope and SE of x_target via Frisch-Waugh-Lovell
  ss_rx    <- sum(rx^2)
  ols_beta <- sum(rx * ry) / ss_rx
  rss      <- sum((ry - ols_beta * rx)^2)
  ols_se   <- sqrt((rss / df_res) / ss_rx)

  if (abs(r) >= 1) {
    t_stat <- sign(r) * Inf
    p_val  <- 0
  } else {
    t_stat <- r * sqrt(df_res / (1 - r^2))
    p_val  <- 2 * stats::pt(abs(t_stat), df = df_res, lower.tail = FALSE)
  }

  # 95% CI via Fisher's z
  if (df_res > 1L && abs(r) < 1) {
    z_val  <- atanh(r)
    z_se   <- 1 / sqrt(df_res - 1)
    z_crit <- stats::qnorm(0.975)
    ci_lo  <- tanh(z_val - z_crit * z_se)
    ci_hi  <- tanh(z_val + z_crit * z_se)
  } else {
    ci_lo <- NA_real_
    ci_hi <- NA_real_
  }

  list(
    r        = r,
    ci_lo    = ci_lo,
    ci_hi    = ci_hi,
    ols_beta = ols_beta,
    ols_se   = ols_se,
    t_stat   = t_stat,
    p_val    = p_val,
    k        = k,
    df       = df_res,
    ok       = TRUE
  )
}

#' Fit covariate-adjusted partial correlation model against TP53 protein
fit_tp53_partial_correlation <- function(
    pred_vec,
    tp53_vec,
    stratum_name,
    is_resid       = FALSE,
    csn_score_vec  = NULL,
    cov_mat        = NULL,
    tp53_mut_ind   = NULL,
    min_n          = MIN_SAMPLES_CORR,
    min_tp53_arm   = MIN_TP53_PER_ARM,
    min_df         = MIN_DF_RES
) {
  empty_res <- function(n_val = 0L, n_m = NA_integer_, n_w = NA_integer_) {
    list(
      partial_r            = NA_real_,
      r_CI_lower           = NA_real_,
      r_CI_upper           = NA_real_,
      ols_beta             = NA_real_,
      ols_se               = NA_real_,
      t_statistic          = NA_real_,
      p_value              = NA_real_,
      spearman_rho         = NA_real_,
      spearman_t_statistic = NA_real_,
      spearman_p_value     = NA_real_,
      unadj_r              = NA_real_,
      unadj_p_value        = NA_real_,
      n_samples            = as.integer(n_val),
      n_mut                = as.integer(n_m),
      n_wt                 = as.integer(n_w),
      n_covariates         = NA_integer_,
      df                   = NA_integer_,
      covariates_used      = NA_character_,
      model_formula        = NA_character_
    )
  }

  is_int <- identical(stratum_name, "TP53_interaction")

  # Select complete finite cases across TP53, predictor, and covariates
  ok <- is.finite(pred_vec) & is.finite(tp53_vec)
  if (is_resid) {
    if (is.null(csn_score_vec)) return(empty_res(0L))
    ok <- ok & is.finite(csn_score_vec)
  }
  if (is_int) {
    if (is.null(tp53_mut_ind)) return(empty_res(0L))
    ok <- ok & is.finite(tp53_mut_ind) & (tp53_mut_ind %in% c(0, 1))
  }
  if (!is.null(cov_mat) && ncol(cov_mat) > 0L) {
    ok_cov <- apply(cov_mat, 1L, function(row) all(is.finite(row)))
    ok <- ok & ok_cov
  }

  n_cc <- as.integer(sum(ok))
  if (is_int) {
    m_cc   <- as.numeric(tp53_mut_ind[ok])
    n_m_cc <- as.integer(sum(m_cc == 1))
    n_w_cc <- as.integer(sum(m_cc == 0))
  } else if (identical(stratum_name, "TP53_MUT")) {
    n_m_cc <- n_cc
    n_w_cc <- 0L
  } else if (identical(stratum_name, "TP53_WT")) {
    n_m_cc <- 0L
    n_w_cc <- n_cc
  } else {
    n_m_cc <- NA_integer_
    n_w_cc <- NA_integer_
  }

  if (n_cc < min_n) return(empty_res(n_cc, n_m_cc, n_w_cc))

  x_cc <- as.numeric(pred_vec[ok])
  y_cc <- as.numeric(tp53_vec[ok])
  csn_cc <- if (is_resid) as.numeric(csn_score_vec[ok]) else NULL

  # Enforce per-arm TP53 completeness and predictor variance
  if (is_int) {
    if (n_m_cc < min_tp53_arm || n_w_cc < min_tp53_arm) {
      return(empty_res(n_cc, n_m_cc, n_w_cc))
    }
    sd_xm <- stats::sd(x_cc[m_cc == 1])
    sd_xw <- stats::sd(x_cc[m_cc == 0])
    if (!is.finite(sd_xm) || sd_xm <= 0 || !is.finite(sd_xw) || sd_xw <= 0) {
      return(empty_res(n_cc, n_m_cc, n_w_cc))
    }
  }

  # Retain non-constant clinical covariates on complete-case subset
  clin_mat   <- NULL
  clin_names <- character(0)
  if (!is.null(cov_mat) && ncol(cov_mat) > 0L) {
    sub_cov <- cov_mat[ok, , drop = FALSE]
    keep_c  <- apply(sub_cov, 2L, function(v) {
      vv <- stats::var(v)
      is.finite(vv) && vv > 0
    })
    if (any(keep_c)) {
      clin_mat   <- sub_cov[, keep_c, drop = FALSE]
      clin_names <- colnames(clin_mat)
    }
  }

  # Build target regressor and nuisance matrix (exact OLS/FWL equivalence)
  if (!is_int) {
    x_target <- x_cc
    nuis_base <- if (is_resid) {
      matrix(csn_cc, ncol = 1L, dimnames = list(NULL, "csn_score_cov"))
    } else {
      NULL
    }
    nuis_full <- if (!is.null(nuis_base) && !is.null(clin_mat)) {
      cbind(nuis_base, clin_mat)
    } else if (!is.null(nuis_base)) {
      nuis_base
    } else {
      clin_mat
    }

    cov_used_terms <- c(if (is_resid) "csn_score_cov", clin_names)
    form_rhs <- paste(c("predictor", cov_used_terms), collapse = " + ")
  } else {
    # Mean-center continuous predictors before forming interaction products
    x_c      <- x_cc - mean(x_cc)
    x_target <- x_c * m_cc

    if (is_resid) {
      csn_c     <- csn_cc - mean(csn_cc)
      nuis_base <- cbind(
        csn_abundance    = x_c,
        TP53_statusMUT   = m_cc,
        csn_score_cov    = csn_c,
        csn_score_x_TP53 = csn_c * m_cc
      )
      cov_used_terms <- c("csn_abundance", "TP53_status", "csn_score_cov",
                          "csn_score_cov:TP53_status", clin_names)
      form_rhs <- paste(
        c("predictor * TP53_status", "csn_score_cov * TP53_status", clin_names),
        collapse = " + "
      )
    } else {
      nuis_base <- cbind(
        csn_abundance  = x_c,
        TP53_statusMUT = m_cc
      )
      cov_used_terms <- c("csn_abundance", "TP53_status", clin_names)
      form_rhs <- paste(c("predictor * TP53_status", clin_names), collapse = " + ")
    }

    nuis_full <- if (!is.null(clin_mat)) cbind(nuis_base, clin_mat) else nuis_base
  }

  cov_used_str <- if (length(cov_used_terms) > 0L) paste(cov_used_terms, collapse = ";") else "none"
  formula_str  <- paste0("TP53_protein ~ ", form_rhs)

  # 1. Primary: exact covariate-adjusted partial Pearson correlation
  core_primary <- fwl_partial_cor_core(
    x_target     = x_target,
    y_resp       = y_cc,
    nuisance_mat = nuis_full,
    min_df       = min_df
  )
  if (!isTRUE(core_primary$ok)) {
    return(empty_res(n_cc, n_m_cc, n_w_cc))
  }

  # 2. Sensitivity A: unadjusted for clinical covariates
  core_unadj <- fwl_partial_cor_core(
    x_target     = x_target,
    y_resp       = y_cc,
    nuisance_mat = nuis_base,
    min_df       = min_df
  )

  # 3. Sensitivity B: Rank-based partial Spearman correlation
  x_rk <- rank(x_cc, ties.method = "average")
  y_rk <- rank(y_cc, ties.method = "average")
  clin_rk <- if (!is.null(clin_mat) && ncol(clin_mat) > 0L) {
    m_rk <- apply(clin_mat, 2L, rank, ties.method = "average")
    if (is.null(dim(m_rk))) m_rk <- matrix(m_rk, ncol = 1L)
    colnames(m_rk) <- colnames(clin_mat)
    m_rk
  } else {
    NULL
  }

  if (!is_int) {
    x_target_rk <- x_rk
    nuis_base_rk <- if (is_resid) {
      matrix(rank(csn_cc, ties.method = "average"), ncol = 1L,
             dimnames = list(NULL, "csn_score_cov"))
    } else {
      NULL
    }
    nuis_full_rk <- if (!is.null(nuis_base_rk) && !is.null(clin_rk)) {
      cbind(nuis_base_rk, clin_rk)
    } else if (!is.null(nuis_base_rk)) {
      nuis_base_rk
    } else {
      clin_rk
    }
  } else {
    x_rk_c      <- x_rk - mean(x_rk)
    x_target_rk <- x_rk_c * m_cc
    if (is_resid) {
      csn_rk_c     <- rank(csn_cc, ties.method = "average") - mean(rank(csn_cc, ties.method = "average"))
      nuis_base_rk <- cbind(
        csn_abundance    = x_rk_c,
        TP53_statusMUT   = m_cc,
        csn_score_cov    = csn_rk_c,
        csn_score_x_TP53 = csn_rk_c * m_cc
      )
    } else {
      nuis_base_rk <- cbind(
        csn_abundance  = x_rk_c,
        TP53_statusMUT = m_cc
      )
    }
    nuis_full_rk <- if (!is.null(clin_rk)) cbind(nuis_base_rk, clin_rk) else nuis_base_rk
  }

  core_sp <- fwl_partial_cor_core(
    x_target     = x_target_rk,
    y_resp       = y_rk,
    nuisance_mat = nuis_full_rk,
    min_df       = min_df
  )

  list(
    partial_r            = core_primary$r,
    r_CI_lower           = core_primary$ci_lo,
    r_CI_upper           = core_primary$ci_hi,
    ols_beta             = core_primary$ols_beta,
    ols_se               = core_primary$ols_se,
    t_statistic          = core_primary$t_stat,
    p_value              = core_primary$p_val,
    spearman_rho         = core_sp$r,
    spearman_t_statistic = core_sp$t_stat,
    spearman_p_value     = core_sp$p_val,
    unadj_r              = core_unadj$r,
    unadj_p_value        = core_unadj$p_val,
    n_samples            = n_cc,
    n_mut                = n_m_cc,
    n_wt                 = n_w_cc,
    n_covariates         = core_primary$k,
    df                   = core_primary$df,
    covariates_used      = cov_used_str,
    model_formula        = formula_str
  )
}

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

  # Cross-cohort heterogeneity: Cochran's Q, Higgins' I^2 (%), DL tau^2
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

#' Pan-cancer meta-analysis for one (stratum, predictor) across CPTAC cohorts
run_combined_meta_one <- function(sub_dt, min_ds = MIN_DATASETS_META) {
  sub_dt <- sub_dt[is.finite(partial_r) & is.finite(p_value) & is.finite(df) & df > 1L]
  if (anyDuplicated(sub_dt$dataset)) {
    sub_dt <- sub_dt[!duplicated(dataset)]
  }
  sub_dt <- sub_dt[order(dataset)]

  n_ds <- as.integer(nrow(sub_dt))
  if (n_ds < min_ds) {
    return(list(
      fisher_RE_meta_r        = NA_real_,
      fisher_RE_r_CI_lower    = NA_real_,
      fisher_RE_r_CI_upper    = NA_real_,
      fisher_RE_p_value       = NA_real_,
      fisher_RE_Z_score       = NA_real_,
      fisher_RE_z_mean        = NA_real_,
      fisher_RE_z_se          = NA_real_,
      het_Q                   = NA_real_,
      het_Q_df                = NA_integer_,
      het_Q_p_value           = NA_real_,
      het_I2_pct              = NA_real_,
      het_tau2                = NA_real_,
      fisher_FE_meta_r        = NA_real_,
      fisher_FE_r_CI_lower    = NA_real_,
      fisher_FE_r_CI_upper    = NA_real_,
      fisher_FE_p_value       = NA_real_,
      fisher_FE_Z_score       = NA_real_,
      stouffer_Z_score        = NA_real_,
      stouffer_p_value        = NA_real_,
      spearman_RE_meta_rho    = NA_real_,
      spearman_RE_Z_score     = NA_real_,
      spearman_RE_p_value     = NA_real_,
      spearman_n_datasets     = 0L,
      weighted_mean_r         = NA_real_,
      mean_r                  = NA_real_,
      sd_r                    = NA_real_,
      n_datasets              = n_ds,
      total_samples           = if (n_ds > 0L) as.integer(sum(sub_dt$n_samples, na.rm = TRUE)) else 0L,
      n_positive              = if (n_ds > 0L) as.integer(sum(sub_dt$partial_r > 0)) else 0L,
      n_negative              = if (n_ds > 0L) as.integer(sum(sub_dt$partial_r < 0)) else 0L,
      direction_consistency   = NA_real_,
      n_pos_sig_datasets      = 0L,
      pos_sig_datasets        = "",
      n_neg_sig_datasets      = 0L,
      neg_sig_datasets        = "",
      n_pos_fdr05_datasets    = 0L,
      n_neg_fdr05_datasets    = 0L,
      datasets                = if (n_ds > 0L) paste(sub_dt$dataset, collapse = "|") else ""
    ))
  }

  # 1. Partial-correlation Fisher's z meta-analysis (RE primary, FE benchmark)
  r_clamped <- pmin(pmax(as.numeric(sub_dt$partial_r), -0.9999999), 0.9999999)
  z_df      <- as.numeric(sub_dt$df) - 1
  yi_pear   <- atanh(r_clamped)
  vi_pear   <- 1 / z_df
  dl_pear   <- dl_meta_from_yi_vi(yi_pear, vi_pear)

  # 2. Sample-size-weighted Liptak-Stouffer Z-score (benchmark)
  p_for_z    <- pmax(pmin(as.numeric(sub_dt$p_value), 1), .Machine$double.xmin)
  z_stouf    <- sign(sub_dt$partial_r) * stats::qnorm(p_for_z / 2, lower.tail = FALSE)
  w_s        <- ifelse(is.finite(sub_dt$n_samples) & sub_dt$n_samples > 0, sqrt(sub_dt$n_samples), 1)
  stouffer_Z <- sum(w_s * z_stouf) / sqrt(sum(w_s^2))
  stouffer_p <- 2 * stats::pnorm(abs(stouffer_Z), lower.tail = FALSE)

  # 3. Rank-based partial Spearman RE sensitivity
  sp_re_rho <- NA_real_
  sp_re_Z   <- NA_real_
  sp_re_p   <- NA_real_
  sp_k      <- 0L
  if ("spearman_rho" %in% names(sub_dt)) {
    rho_raw <- as.numeric(sub_dt$spearman_rho)
    ok_sp   <- is.finite(rho_raw) & is.finite(z_df) & (z_df >= 1)
    if (sum(ok_sp) >= min_ds) {
      rho_cl    <- pmin(pmax(rho_raw[ok_sp], -0.9999999), 0.9999999)
      yi_sp     <- atanh(rho_cl)
      vi_sp     <- (1 + (rho_cl^2) / 2) / z_df[ok_sp]
      dl_sp     <- dl_meta_from_yi_vi(yi_sp, vi_sp)
      sp_re_rho <- tanh(dl_sp$mu_re)
      sp_re_Z   <- dl_sp$z_re
      sp_re_p   <- dl_sp$p_re
      sp_k      <- dl_sp$k
    }
  }

  # 4. Replication & descriptive summaries
  n_pos           <- as.integer(sum(sub_dt$partial_r > 0))
  n_neg           <- as.integer(sum(sub_dt$partial_r < 0))
  dir_consistency <- max(n_pos, n_neg) / n_ds
  pos_sig_idx     <- which(sub_dt$partial_r > 0 & sub_dt$p_value < 0.05)
  neg_sig_idx     <- which(sub_dt$partial_r < 0 & sub_dt$p_value < 0.05)
  n_pos_fdr05     <- as.integer(sum(sub_dt$partial_r > 0 & is.finite(sub_dt$BH_FDR) & sub_dt$BH_FDR < FDR_SIG_CUTOFF))
  n_neg_fdr05     <- as.integer(sum(sub_dt$partial_r < 0 & is.finite(sub_dt$BH_FDR) & sub_dt$BH_FDR < FDR_SIG_CUTOFF))

  w_n      <- ifelse(is.finite(sub_dt$n_samples) & sub_dt$n_samples > 0, sub_dt$n_samples, 1)
  w_mean_r <- sum(w_n * sub_dt$partial_r) / sum(w_n)

  list(
    fisher_RE_meta_r        = tanh(dl_pear$mu_re),
    fisher_RE_r_CI_lower    = tanh(dl_pear$ci_re_lo),
    fisher_RE_r_CI_upper    = tanh(dl_pear$ci_re_hi),
    fisher_RE_p_value       = dl_pear$p_re,
    fisher_RE_Z_score       = dl_pear$z_re,
    fisher_RE_z_mean        = dl_pear$mu_re,
    fisher_RE_z_se          = dl_pear$se_re,
    het_Q                   = dl_pear$het_Q,
    het_Q_df                = dl_pear$het_Q_df,
    het_Q_p_value           = dl_pear$het_Q_p,
    het_I2_pct              = dl_pear$het_I2,
    het_tau2                = dl_pear$het_tau2,
    fisher_FE_meta_r        = tanh(dl_pear$mu_fe),
    fisher_FE_r_CI_lower    = tanh(dl_pear$ci_fe_lo),
    fisher_FE_r_CI_upper    = tanh(dl_pear$ci_fe_hi),
    fisher_FE_p_value       = dl_pear$p_fe,
    fisher_FE_Z_score       = dl_pear$z_fe,
    stouffer_Z_score        = stouffer_Z,
    stouffer_p_value        = stouffer_p,
    spearman_RE_meta_rho    = sp_re_rho,
    spearman_RE_Z_score     = sp_re_Z,
    spearman_RE_p_value     = sp_re_p,
    spearman_n_datasets     = as.integer(sp_k),
    weighted_mean_r         = w_mean_r,
    mean_r                  = mean(sub_dt$partial_r),
    sd_r                    = if (n_ds > 1L) stats::sd(sub_dt$partial_r) else NA_real_,
    n_datasets              = n_ds,
    total_samples           = as.integer(sum(sub_dt$n_samples, na.rm = TRUE)),
    n_positive              = n_pos,
    n_negative              = n_neg,
    direction_consistency   = dir_consistency,
    n_pos_sig_datasets      = as.integer(length(pos_sig_idx)),
    pos_sig_datasets        = if (length(pos_sig_idx) > 0L) paste(sub_dt$dataset[pos_sig_idx], collapse = "|") else "",
    n_neg_sig_datasets      = as.integer(length(neg_sig_idx)),
    neg_sig_datasets        = if (length(neg_sig_idx) > 0L) paste(sub_dt$dataset[neg_sig_idx], collapse = "|") else "",
    n_pos_fdr05_datasets    = n_pos_fdr05,
    n_neg_fdr05_datasets    = n_neg_fdr05,
    datasets                = paste(sub_dt$dataset, collapse = "|")
  )
}

#' Fisher r-to-z comparison between TP53_MUT and TP53_WT partial correlations
compare_tp53_mut_vs_wt_fisherz <- function(grand_dt) {
  mut_dt <- grand_dt[stratum == "TP53_MUT"]
  wt_dt  <- grand_dt[stratum == "TP53_WT"]
  if (nrow(mut_dt) == 0L || nrow(wt_dt) == 0L) return(NULL)

  keep_cols <- c("dataset", "predictor", "partial_r", "p_value", "BH_FDR",
                 "n_samples", "n_covariates", "df")
  merged <- merge(
    mut_dt[, keep_cols, with = FALSE],
    wt_dt[,  keep_cols, with = FALSE],
    by       = c("dataset", "predictor"),
    suffixes = c("_MUT", "_WT")
  )
  if (nrow(merged) == 0L) return(NULL)

  valid <- is.finite(merged$partial_r_MUT) & is.finite(merged$partial_r_WT) &
    is.finite(merged$df_MUT) & is.finite(merged$df_WT) &
    (merged$df_MUT > 1L) & (merged$df_WT > 1L)

  merged[, `:=`(
    delta_r         = partial_r_MUT - partial_r_WT,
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
    r_m  <- pmin(pmax(merged$partial_r_MUT[valid], -0.9999999), 0.9999999)
    r_w  <- pmin(pmax(merged$partial_r_WT[valid],  -0.9999999), 0.9999999)
    z_m  <- atanh(r_m)
    z_w  <- atanh(r_w)
    v_m  <- 1 / (merged$df_MUT[valid] - 1)
    v_w  <- 1 / (merged$df_WT[valid]  - 1)
    v_d  <- v_m + v_w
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

  merged[, BH_FDR_diff := {
    out  <- rep(NA_real_, .N)
    ok_p <- is.finite(p_value_diff)
    if (any(ok_p)) out[ok_p] <- stats::p.adjust(p_value_diff[ok_p], method = "BH")
    out
  }, by = .(dataset)]

  merged[, pred_ord := match(predictor, PRED_ORDER_ALL)]
  data.table::setorder(merged, dataset, pred_ord)
  merged[, pred_ord := NULL]
  merged
}

#' Compute x-axis positions with gaps between predictor blocks
compute_block_xpos <- function(present_preds, gap = 0.4) {
  block_of <- function(p) {
    if (p == "CSN_SCORE") return(1L)
    if (startsWith(p, "resid_")) return(3L)
    2L
  }
  pos_map <- numeric(length(present_preds))
  names(pos_map) <- present_preds
  pos <- 0
  prev_block <- NA_integer_
  for (p in present_preds) {
    blk <- block_of(p)
    if (!is.na(prev_block) && blk != prev_block) {
      pos <- pos + gap
    }
    pos <- pos + 1
    pos_map[p] <- pos
    prev_block <- blk
  }
  pos_map
}

#' Save ggplot object cleanly to 600 DPI LZW TIFF and/or editable vector PDF
save_heatmap_files <- function(g, out_dir, base_bn, width, height,
                               out_formats = OUT_FORMATS, dpi = OUT_DPI,
                               log_tag = "") {
  fmts   <- toupper(out_formats)
  any_ok <- FALSE

  for (f in fmts) {
    target <- file.path(out_dir, paste0(base_bn, ".", tolower(f)))
    if (f == "TIFF") {
      tryCatch({
        if (HAS_RAGG) {
          ragg::agg_tiff(
            filename    = target,
            width       = width,
            height      = height,
            units       = "in",
            res         = dpi,
            background  = "white",
            compression = "lzw"
          )
          tryCatch(
            invisible(print(g)),
            finally = grDevices::dev.off()
          )
        } else {
          ggplot2::ggsave(
            filename    = target,
            plot        = g,
            width       = width,
            height      = height,
            units       = "in",
            dpi         = dpi,
            bg          = "white",
            compression = "lzw",
            limitsize   = FALSE
          )
        }
        message(sprintf("  %s Saved: %s", log_tag, basename(target)))
        any_ok <- TRUE
      }, error = function(e) {
        message(sprintf("  %s TIFF save failed: %s", log_tag, conditionMessage(e)))
      })
    } else if (f %in% c("PDF", "PNG", "JPG", "JPEG")) {
      tryCatch({
        ggplot2::ggsave(
          filename  = target,
          plot      = g,
          width     = width,
          height    = height,
          units     = "in",
          dpi       = dpi,
          bg        = "white",
          limitsize = FALSE
        )
        message(sprintf("  %s Saved: %s", log_tag, basename(target)))
        any_ok <- TRUE
      }, error = function(e) {
        message(sprintf("  %s %s save failed: %s", log_tag, f, conditionMessage(e)))
      })
    }
  }

  any_ok
}

#' Compute clean symmetric diverging colorbar limit [-L, L]
compute_symmetric_limit <- function(vals, is_corr = TRUE, fixed_limit = FIXED_COLOR_LIMIT_R) {
  if (is_corr && !is.null(fixed_limit) && is.finite(fixed_limit) && fixed_limit > 0) {
    return(min(1, as.numeric(fixed_limit)))
  }
  fin_vals <- vals[is.finite(vals)]
  if (length(fin_vals) == 0L) {
    return(if (is_corr) 0.5 else 2.0)
  }
  max_abs <- max(abs(fin_vals))
  if (!is.finite(max_abs) || max_abs <= 0) {
    return(if (is_corr) 0.5 else 2.0)
  }
  if (is_corr) {
    L <- ceiling(max_abs * 10) / 10
    L <- max(0.3, min(1.0, L))
  } else {
    L <- max(2.0, ceiling(max_abs * 2) / 2)
  }
  L
}

#' Build wide-format Source Data table
build_wide_source_data <- function(sub_dt, row_col, row_order, present_preds,
                                   val_col, fdr_col, val_prefix, fdr_prefix) {
  work <- data.table::copy(sub_dt[get(row_col) %in% row_order & predictor %in% present_preds])
  work[, .row := as.character(get(row_col))]
  work[, .val := as.numeric(get(val_col))]
  work[, .fdr := as.numeric(get(fdr_col))]
  work <- unique(work, by = c(".row", "predictor"))

  if (nrow(work) == 0L) {
    out <- data.table::data.table(.row = row_order)
    data.table::setnames(out, ".row", row_col)
    return(out)
  }

  wide_val <- data.table::dcast(work, .row ~ predictor, value.var = ".val")
  wide_fdr <- data.table::dcast(work, .row ~ predictor, value.var = ".fdr")

  v_cols <- setdiff(names(wide_val), ".row")
  f_cols <- setdiff(names(wide_fdr), ".row")
  if (length(v_cols) > 0L) data.table::setnames(wide_val, v_cols, paste0(val_prefix, "_", v_cols))
  if (length(f_cols) > 0L) data.table::setnames(wide_fdr, f_cols, paste0(fdr_prefix, "_", f_cols))

  wide_out <- merge(wide_val, wide_fdr, by = ".row", all = TRUE)
  wide_out <- merge(
    data.table::data.table(.row = row_order),
    wide_out,
    by    = ".row",
    all.x = TRUE,
    sort  = FALSE
  )
  wide_out <- wide_out[match(row_order, wide_out$.row)]
  data.table::setnames(wide_out, ".row", row_col)

  ord_cols <- c(
    row_col,
    intersect(paste0(val_prefix, "_", present_preds), names(wide_out)),
    intersect(paste0(fdr_prefix, "_", present_preds), names(wide_out))
  )
  extra_cols <- setdiff(names(wide_out), ord_cols)
  data.table::setcolorder(wide_out, c(ord_cols, extra_cols))
  wide_out
}

#' Render and export 4-stratum TP53 protein correlation heatmap
plot_tp53_four_stratum_heatmap <- function(
    plot_dt,
    val_col,
    fdr_col,
    legend_title,
    title_txt,
    subtitle_txt,
    caption_txt,
    out_dir,
    base_bn,
    pred_subset     = PRED_ORDER_ALL,
    keep_all_preds  = KEEP_ALL_PREDICTOR_COLS,
    is_corr_metric  = TRUE,
    val_prefix      = "partial_r",
    fdr_prefix      = "BH_FDR",
    palette         = HM_PALETTES[[HM_COLORSET]],
    out_formats     = OUT_FORMATS,
    dpi             = OUT_DPI,
    log_tag         = ""
) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  work_dt <- data.table::copy(plot_dt)
  work_dt[, fill_val := as.numeric(get(val_col))]
  work_dt[, fdr_val  := as.numeric(get(fdr_col))]

  if (isTRUE(keep_all_preds)) {
    present_preds <- pred_subset
  } else {
    fin_preds     <- unique(work_dt[is.finite(fill_val)]$predictor)
    present_preds <- intersect(pred_subset, fin_preds)
  }

  if (length(present_preds) == 0L) {
    message(sprintf("  %s No predictors with finite values; skipping.", log_tag))
    return(invisible(NULL))
  }

  work_dt <- work_dt[predictor %in% present_preds & stratum %in% TP53_STRATA]
  work_dt <- unique(work_dt, by = c("stratum", "predictor"))

  # Complete full grid so untested cells render in grey
  pos_map <- compute_block_xpos(present_preds, gap = 0.4)
  grid_dt <- data.table::CJ(predictor = present_preds, stratum = TP53_STRATA, unique = TRUE)
  grid_dt <- merge(
    grid_dt,
    work_dt[, .(predictor, stratum, fill_val, fdr_val)],
    by    = c("predictor", "stratum"),
    all.x = TRUE
  )
  # Order y-axis from TP53_all (top) to TP53_interaction (bottom)
  grid_dt[, stratum_f := factor(stratum, levels = rev(TP53_STRATA))]
  grid_dt[, xpos      := unname(pos_map[predictor])]

  L <- compute_symmetric_limit(grid_dt$fill_val, is_corr = is_corr_metric)

  sig_dt <- grid_dt[is.finite(fdr_val) & fdr_val < FDR_SIG_CUTOFF & is.finite(fill_val)]

  # Compute figure dimensions for square cells
  n_rows      <- length(TP53_STRATA)
  x_span      <- (max(pos_map[present_preds]) - min(pos_map[present_preds])) + 1.2
  y_span      <- n_rows + 1.2
  cell_in     <- 0.36
  y_disp_lbls <- unname(STRATUM_DISPLAY_LABELS[TP53_STRATA])
  max_y_chars <- max(nchar(y_disp_lbls), na.rm = TRUE)
  max_x_chars <- max(nchar(present_preds), na.rm = TRUE)

  left_in     <- max(2.2, min(4.2, max_y_chars * 0.088 + 0.55))
  right_in    <- max(2.0, max_x_chars * 0.068 + 1.25)
  W           <- max(6.8, x_span * cell_in + left_in + right_in)

  wrap_w        <- max(42L, floor((W - 0.8) * 9.5))
  title_wrapped <- paste(strwrap(title_txt, width = wrap_w), collapse = "\n")
  sub_wrapped   <- if (!is.null(subtitle_txt) && nzchar(subtitle_txt)) {
    paste(strwrap(subtitle_txt, width = max(52L, floor((W - 0.8) * 11.2))), collapse = "\n")
  } else {
    NULL
  }
  n_title_lines <- length(strsplit(title_wrapped, "\n", fixed = TRUE)[[1L]])
  n_sub_lines   <- if (!is.null(sub_wrapped)) length(strsplit(sub_wrapped, "\n", fixed = TRUE)[[1L]]) else 0L

  top_in    <- max(1.85, max_x_chars * 0.072 + 0.72 + n_title_lines * 0.24 + n_sub_lines * 0.20)
  bottom_in <- 0.52
  H         <- max(3.6, y_span * cell_in + top_in + bottom_in)

  # ggplot2 >= 3.5 / 4.x compliant colorbar guide matched to 4-row panel height
  cbar_guide <- ggplot2::guide_colorbar(
    theme = ggplot2::theme(
      legend.key.width  = grid::unit(0.18, "in"),
      legend.key.height = grid::unit(1.25, "in"),
      legend.ticks      = ggplot2::element_line(colour = "black", linewidth = 0.35),
      legend.frame      = ggplot2::element_rect(colour = "black", linewidth = 0.40)
    )
  )

  g <- ggplot2::ggplot(grid_dt, ggplot2::aes(x = xpos, y = stratum_f, fill = fill_val)) +
    ggplot2::geom_tile(width = 0.92, height = 0.92, colour = NA)

  if (nrow(sig_dt) > 0L) {
    g <- g + ggplot2::geom_text(
      data        = sig_dt,
      ggplot2::aes(x = xpos, y = stratum_f, label = "*"),
      size        = 4.6,
      colour      = "black",
      fontface    = "bold",
      vjust       = 0.76,
      inherit.aes = FALSE
    )
  }

  g <- g +
    ggplot2::scale_fill_gradient2(
      low      = palette[["neg"]],
      mid      = palette[["mid"]],
      high     = palette[["pos"]],
      limits   = c(-L, L),
      midpoint = 0,
      oob      = scales::squish,
      na.value = "grey88",
      name     = legend_title,
      guide    = cbar_guide
    ) +
    ggplot2::scale_x_continuous(
      breaks   = unname(pos_map[present_preds]),
      labels   = present_preds,
      expand   = ggplot2::expansion(add = c(0.6, 0.6)),
      position = "top"
    ) +
    ggplot2::scale_y_discrete(
      labels = STRATUM_DISPLAY_LABELS,
      expand = ggplot2::expansion(add = c(0.6, 0.6))
    ) +
    ggplot2::labs(
      x        = NULL,
      y        = NULL,
      title    = title_wrapped,
      subtitle = sub_wrapped,
      caption  = caption_txt
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      panel.grid        = ggplot2::element_blank(),
      text              = ggplot2::element_text(colour = "black"),
      plot.title        = ggplot2::element_text(size = 11.5, face = "bold", colour = "black",
                                                hjust = 0, margin = ggplot2::margin(b = 5)),
      plot.subtitle     = ggplot2::element_text(size = 9.0, colour = "black",
                                                hjust = 0, margin = ggplot2::margin(b = 8)),
      plot.caption      = ggplot2::element_text(size = 8.5, colour = "black",
                                                hjust = 1, margin = ggplot2::margin(t = 6)),
      axis.title        = ggplot2::element_text(colour = "black"),
      axis.text         = ggplot2::element_text(colour = "black"),
      axis.text.x.top   = ggplot2::element_text(angle = 45, hjust = 0, vjust = 0, size = 9.5,
                                                colour = "black", margin = ggplot2::margin(b = 8)),
      axis.text.y       = ggplot2::element_text(size = 9.8, colour = "black"),
      legend.title      = ggplot2::element_text(size = 9.8, colour = "black",
                                                margin = ggplot2::margin(b = 5)),
      legend.text       = ggplot2::element_text(size = 8.8, colour = "black"),
      legend.position   = "right",
      plot.margin       = ggplot2::margin(10, 20, 10, 10),
      plot.background   = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background  = ggplot2::element_rect(fill = "white", colour = NA)
    ) +
    ggplot2::coord_fixed(ratio = 1, clip = "off")

  save_heatmap_files(
    g = g, out_dir = out_dir, base_bn = base_bn,
    width = W, height = H, out_formats = out_formats, dpi = dpi, log_tag = log_tag
  )

  # Export plotted source data
  export_long <- data.table::copy(work_dt)
  export_long[, c("fill_val", "fdr_val") := NULL]
  export_long[, st_ord   := match(stratum, TP53_STRATA)]
  export_long[, pred_ord := match(predictor, present_preds)]
  data.table::setorder(export_long, st_ord, pred_ord)
  export_long[, c("st_ord", "pred_ord") := NULL]
  data.table::fwrite(export_long, file.path(out_dir, paste0(base_bn, "_data.csv")))

  # Export wide-format Source Data table (4 strata rows x predictor metrics)
  wide_dt <- build_wide_source_data(
    sub_dt        = work_dt,
    row_col       = "stratum",
    row_order     = TP53_STRATA,
    present_preds = present_preds,
    val_col       = val_col,
    fdr_col       = fdr_col,
    val_prefix    = val_prefix,
    fdr_prefix    = fdr_prefix
  )
  wide_dt[, stratum_label := unname(STRATUM_DISPLAY_LABELS[stratum])]
  data.table::setcolorder(wide_dt, c("stratum", "stratum_label",
                                     setdiff(names(wide_dt), c("stratum", "stratum_label"))))
  data.table::fwrite(wide_dt, file.path(out_dir, paste0(base_bn, "_wide.csv")))

  invisible(list(plot = g, width = W, height = H, present_preds = present_preds))
}

#' Render and export cross-dataset overview heatmap for one TP53 stratum
plot_cross_dataset_overview_heatmap <- function(
    cohort_sub_dt,
    meta_sub_dt,
    stratum_name,
    out_dir,
    base_bn,
    pred_subset = PRED_ORDER_ALL,
    variant_lbl = NULL,
    palette     = HM_PALETTES[[HM_COLORSET]],
    out_formats = OUT_FORMATS,
    dpi         = OUT_DPI
) {
  log_tag <- sprintf("[Overview|%s%s]", stratum_name,
                     if (is.null(variant_lbl)) "" else paste0("|", variant_lbl))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  active_ds <- if (identical(stratum_name, "TP53_all")) {
    DATASETS
  } else {
    setdiff(DATASETS, DS_SKIP_TP53_STRATIFICATION)
  }

  c_part <- cohort_sub_dt[dataset %in% active_ds & predictor %in% pred_subset, .(
    row_id    = dataset,
    predictor = predictor,
    fill_val  = as.numeric(partial_r),
    fdr_val   = as.numeric(BH_FDR),
    p_value   = as.numeric(p_value),
    n_samples = as.integer(n_samples)
  )]

  m_part <- if (!is.null(meta_sub_dt) && nrow(meta_sub_dt) > 0L) {
    meta_sub_dt[predictor %in% pred_subset, .(
      row_id    = "Meta-Analysis (RE)",
      predictor = predictor,
      fill_val  = as.numeric(fisher_RE_meta_r),
      fdr_val   = as.numeric(fisher_RE_BH_FDR),
      p_value   = as.numeric(fisher_RE_p_value),
      n_samples = as.integer(total_samples)
    )]
  } else {
    data.table::data.table()
  }

  comb_dt <- data.table::rbindlist(list(c_part, m_part), use.names = TRUE, fill = TRUE)
  fin_preds <- unique(comb_dt[is.finite(fill_val)]$predictor)
  present_preds <- intersect(pred_subset, fin_preds)
  if (length(present_preds) == 0L) return(invisible(NULL))

  has_meta  <- (nrow(m_part) > 0L) && ("fill_val" %in% names(m_part)) && any(is.finite(m_part$fill_val))
  row_order <- if (has_meta) c(active_ds, "Meta-Analysis (RE)") else active_ds

  # Numeric y-positions for cohorts and separated Meta-Analysis row
  y_pos_map <- numeric(length(row_order))
  names(y_pos_map) <- row_order
  cur_y <- 0
  for (r_nm in rev(row_order)) {
    cur_y <- cur_y + 1
    y_pos_map[r_nm] <- cur_y
    if (has_meta && identical(r_nm, "Meta-Analysis (RE)")) {
      cur_y <- cur_y + 0.45
    }
  }

  pos_map <- compute_block_xpos(present_preds, gap = 0.4)
  grid_dt <- data.table::CJ(predictor = present_preds, row_id = row_order, unique = TRUE)
  grid_dt <- merge(
    grid_dt,
    unique(comb_dt, by = c("predictor", "row_id")),
    by    = c("predictor", "row_id"),
    all.x = TRUE
  )
  grid_dt[, xpos := unname(pos_map[predictor])]
  grid_dt[, ypos := unname(y_pos_map[row_id])]

  L <- compute_symmetric_limit(grid_dt$fill_val, is_corr = TRUE)
  sig_dt <- grid_dt[is.finite(fdr_val) & fdr_val < FDR_SIG_CUTOFF & is.finite(fill_val)]

  x_span      <- (max(pos_map[present_preds]) - min(pos_map[present_preds])) + 1.2
  y_span      <- (max(y_pos_map) - min(y_pos_map)) + 1.2
  cell_in     <- 0.30
  max_y_chars <- max(nchar(row_order), na.rm = TRUE)
  max_x_chars <- max(nchar(present_preds), na.rm = TRUE)
  left_in     <- max(1.8, min(3.8, max_y_chars * 0.088 + 0.55))
  right_in    <- max(2.0, max_x_chars * 0.066 + 1.25)
  W           <- max(6.6, x_span * cell_in + left_in + right_in)

  ttl_raw <- if (is.null(variant_lbl)) {
    sprintf("CSN Subunits vs %s Across CPTAC Cohorts", unname(STRATUM_DISPLAY_LABELS[stratum_name]))
  } else {
    sprintf("CSN Subunits vs %s Across CPTAC Cohorts (%s)",
            unname(STRATUM_DISPLAY_LABELS[stratum_name]), variant_lbl)
  }
  title_wrapped <- paste(strwrap(ttl_raw, width = max(42L, floor((W - 0.8) * 9.5))), collapse = "\n")
  sub_txt       <- sprintf("Covariate-adjusted partial Pearson r & DerSimonian-Laird RE Meta r | * BH FDR < %.2f | Grey: NA",
                           FDR_SIG_CUTOFF)
  sub_wrapped   <- paste(strwrap(sub_txt, width = max(52L, floor((W - 0.8) * 11.2))), collapse = "\n")
  n_title_lines <- length(strsplit(title_wrapped, "\n", fixed = TRUE)[[1L]])
  n_sub_lines   <- length(strsplit(sub_wrapped,   "\n", fixed = TRUE)[[1L]])

  top_in    <- max(1.85, max_x_chars * 0.070 + 0.72 + n_title_lines * 0.24 + n_sub_lines * 0.20)
  bottom_in <- 0.52
  H         <- max(4.2, y_span * cell_in + top_in + bottom_in)

  cbar_guide <- ggplot2::guide_colorbar(
    theme = ggplot2::theme(
      legend.key.width  = grid::unit(0.18, "in"),
      legend.key.height = grid::unit(1.85, "in"),
      legend.ticks      = ggplot2::element_line(colour = "black", linewidth = 0.35),
      legend.frame      = ggplot2::element_rect(colour = "black", linewidth = 0.40)
    )
  )

  # Bold Meta-Analysis y-axis label via plotmath
  y_labels_asc <- rev(row_order)
  y_breaks_asc <- unname(y_pos_map[y_labels_asc])
  y_label_expr <- as.expression(lapply(y_labels_asc, function(lbl) {
    if (identical(lbl, "Meta-Analysis (RE)")) bquote(bold(.(lbl))) else lbl
  }))

  g <- ggplot2::ggplot(grid_dt, ggplot2::aes(x = xpos, y = ypos, fill = fill_val)) +
    ggplot2::geom_tile(width = 0.92, height = 0.92, colour = NA)

  if (nrow(sig_dt) > 0L) {
    g <- g + ggplot2::geom_text(
      data        = sig_dt,
      ggplot2::aes(x = xpos, y = ypos, label = "*"),
      size        = 4.2,
      colour      = "black",
      fontface    = "bold",
      vjust       = 0.76,
      inherit.aes = FALSE
    )
  }

  g <- g +
    ggplot2::scale_fill_gradient2(
      low      = palette[["neg"]],
      mid      = palette[["mid"]],
      high     = palette[["pos"]],
      limits   = c(-L, L),
      midpoint = 0,
      oob      = scales::squish,
      na.value = "grey88",
      name     = "Partial r /\nMeta r (RE)",
      guide    = cbar_guide
    ) +
    ggplot2::scale_x_continuous(
      breaks   = unname(pos_map[present_preds]),
      labels   = present_preds,
      expand   = ggplot2::expansion(add = c(0.6, 0.6)),
      position = "top"
    ) +
    ggplot2::scale_y_continuous(
      breaks = y_breaks_asc,
      labels = y_label_expr,
      expand = ggplot2::expansion(add = c(0.6, 0.6))
    ) +
    ggplot2::labs(
      x        = NULL,
      y        = NULL,
      title    = title_wrapped,
      subtitle = sub_wrapped,
      caption  = sprintf("* BH FDR < %.2f (%s scope) | Adjusted for Sex, Age, WES_purity (+ CSN_SCORE for resid_*)",
                         FDR_SIG_CUTOFF, FDR_SCOPE)
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      panel.grid        = ggplot2::element_blank(),
      text              = ggplot2::element_text(colour = "black"),
      plot.title        = ggplot2::element_text(size = 11.5, face = "bold", colour = "black",
                                                hjust = 0, margin = ggplot2::margin(b = 5)),
      plot.subtitle     = ggplot2::element_text(size = 9.0, colour = "black",
                                                hjust = 0, margin = ggplot2::margin(b = 8)),
      plot.caption      = ggplot2::element_text(size = 8.5, colour = "black",
                                                hjust = 1, margin = ggplot2::margin(t = 6)),
      axis.title        = ggplot2::element_text(colour = "black"),
      axis.text         = ggplot2::element_text(colour = "black"),
      axis.text.x.top   = ggplot2::element_text(angle = 45, hjust = 0, vjust = 0, size = 9.2,
                                                colour = "black", margin = ggplot2::margin(b = 8)),
      axis.text.y       = ggplot2::element_text(size = 9.5, colour = "black"),
      legend.title      = ggplot2::element_text(size = 9.5, colour = "black",
                                                margin = ggplot2::margin(b = 5)),
      legend.text       = ggplot2::element_text(size = 8.8, colour = "black"),
      legend.position   = "right",
      plot.margin       = ggplot2::margin(10, 20, 10, 10),
      plot.background   = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background  = ggplot2::element_rect(fill = "white", colour = NA)
    ) +
    ggplot2::coord_fixed(ratio = 1, clip = "off")

  save_heatmap_files(
    g = g, out_dir = out_dir, base_bn = base_bn,
    width = W, height = H, out_formats = out_formats, dpi = dpi, log_tag = log_tag
  )

  # Export long and wide source tables
  exp_long <- data.table::copy(grid_dt[, .(row_id, predictor, partial_or_meta_r = fill_val,
                                           BH_FDR = fdr_val, p_value, n_samples)])
  exp_long[, r_ord := match(row_id, row_order)]
  exp_long[, p_ord := match(predictor, present_preds)]
  data.table::setorder(exp_long, r_ord, p_ord)
  exp_long[, c("r_ord", "p_ord") := NULL]
  data.table::fwrite(exp_long, file.path(out_dir, paste0(base_bn, "_data.csv")))

  wide_dt <- build_wide_source_data(
    sub_dt        = grid_dt,
    row_col       = "row_id",
    row_order     = row_order,
    present_preds = present_preds,
    val_col       = "fill_val",
    fdr_col       = "fdr_val",
    val_prefix    = "r",
    fdr_prefix    = "BH_FDR"
  )
  data.table::setnames(wide_dt, "row_id", "cohort_or_meta")
  data.table::fwrite(wide_dt, file.path(out_dir, paste0(base_bn, "_wide.csv")))

  invisible(list(plot = g, width = W, height = H))
}

#' Write styled multi-sheet Excel master workbook (sanitizing Inf/-Inf values)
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
    obj <- sheets_list[[sheet_name]]
    if (is.null(obj) || nrow(obj) == 0L) next
    df_sheet <- as.data.frame(obj, stringsAsFactors = FALSE, check.names = FALSE)
    for (j in seq_along(df_sheet)) {
      if (is.numeric(df_sheet[[j]])) {
        df_sheet[[j]][!is.finite(df_sheet[[j]])] <- NA_real_
      }
    }
    safe_sheet <- substr(sheet_name, 1L, 31L)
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

# ==============================================================================
# Section 4: Cohort Loader & Per-Stratum Correlation Runner
# ==============================================================================

#' Load proteomics, clinical metadata, and phenotype per cohort
load_cohort_data <- function(ds_id,
                             subunits = CSN_SUBUNITS,
                             sym2ens  = symbol_to_ensembl) {
  prot_dt <- data.table::fread(
    prot_paths[[ds_id]],
    header      = TRUE,
    check.names = FALSE,
    na.strings  = c("NA", "NaN", "nan", "")
  )
  idx_col          <- names(prot_dt)[1L]
  ensembl_ids_raw  <- as.character(prot_dt[[idx_col]])
  ensembl_ids_base <- sub("\\.[0-9]+$", "", ensembl_ids_raw)
  all_sample_ids   <- setdiff(names(prot_dt), idx_col)

  # Extract TP53 protein abundance row
  tp53_ens <- unname(sym2ens["TP53"])
  tp53_hit <- which(ensembl_ids_base == tp53_ens)
  if (length(tp53_hit) == 0L) {
    warning(sprintf("[%s] TP53 (%s) not found in proteomics data; skipping cohort.",
                    ds_id, tp53_ens))
    return(NULL)
  }
  tp53_vec <- as.numeric(unlist(
    prot_dt[tp53_hit[1L], all_sample_ids, with = FALSE],
    use.names = FALSE
  ))
  names(tp53_vec) <- all_sample_ids
  tp53_vec[!is.finite(tp53_vec)] <- NA_real_

  # Extract CSN subunit protein rows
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

  csn_mat <- as.matrix(prot_dt[unname(csn_row_idx), all_sample_ids, with = FALSE])
  rownames(csn_mat) <- names(csn_row_idx)
  colnames(csn_mat) <- all_sample_ids
  storage.mode(csn_mat) <- "double"
  csn_mat[!is.finite(csn_mat)] <- NA_real_

  # Clinical metadata (Sex, Age)
  meta_dt <- data.table::fread(meta_paths[[ds_id]], header = TRUE, check.names = FALSE)
  if (nrow(meta_dt) > 0L && identical(as.character(meta_dt[[1L]][1L]), "data_type")) {
    meta_dt <- meta_dt[-1L, ]
  }
  meta_id_col <- names(meta_dt)[1L]
  meta_dt     <- unique(meta_dt, by = meta_id_col)
  meta_df     <- as.data.frame(meta_dt, check.names = FALSE)
  rownames(meta_df) <- as.character(meta_df[[meta_id_col]])

  # Phenotype metadata (WES_purity)
  pheno_dt     <- data.table::fread(pheno_paths[[ds_id]], header = TRUE, check.names = FALSE)
  pheno_id_col <- names(pheno_dt)[1L]
  pheno_dt     <- unique(pheno_dt, by = pheno_id_col)
  pheno_df     <- as.data.frame(pheno_dt, check.names = FALSE)
  rownames(pheno_df) <- as.character(pheno_df[[pheno_id_col]])

  message(sprintf(
    "[%s] Loaded cohort: %d tumor samples | TP53 finite: %d / %d (%.1f%%) | CSN subunits: %d / %d",
    ds_id, length(all_sample_ids),
    sum(is.finite(tp53_vec)), length(tp53_vec),
    100 * sum(is.finite(tp53_vec)) / max(1L, length(tp53_vec)),
    nrow(csn_mat), length(subunits)
  ))

  list(
    ds_id          = ds_id,
    all_sample_ids = all_sample_ids,
    tp53_ensembl   = ensembl_ids_raw[tp53_hit[1L]],
    tp53_vec       = tp53_vec,
    csn_mat        = csn_mat,
    meta_df        = meta_df,
    pheno_df       = pheno_df
  )
}

#' Run TP53 protein correlation analysis for one cohort/stratum
run_tp53_correlation_one_stratum <- function(
    cohort_obj,
    stratum_name  = "TP53_all",
    sample_subset = NULL,
    tp53_lists    = NULL
) {
  ds_id    <- cohort_obj$ds_id
  csn_mat  <- cohort_obj$csn_mat
  tp53_vec <- cohort_obj$tp53_vec
  meta_df  <- cohort_obj$meta_df
  pheno_df <- cohort_obj$pheno_df

  all_sample_ids <- cohort_obj$all_sample_ids
  if (!is.null(sample_subset)) {
    sam_stratum <- intersect(sample_subset, all_sample_ids)
    if (length(sam_stratum) < MIN_SAMPLES_CORR) {
      message(sprintf("[%s|%s] Only %d samples after TP53 subsetting (need >= %d); skipping.",
                      ds_id, stratum_name, length(sam_stratum), MIN_SAMPLES_CORR))
      return(NULL)
    }
    csn_mat        <- csn_mat[, sam_stratum, drop = FALSE]
    tp53_vec       <- tp53_vec[sam_stratum]
    all_sample_ids <- sam_stratum
  }

  # TP53 protein coverage & distribution QC for this (cohort, stratum)
  tp53_fin <- tp53_vec[is.finite(tp53_vec)]
  qc_row <- data.frame(
    dataset          = ds_id,
    stratum          = stratum_name,
    n_stratum_total  = as.integer(length(all_sample_ids)),
    n_tp53_finite    = as.integer(length(tp53_fin)),
    pct_tp53_finite  = round(100 * length(tp53_fin) / max(1L, length(all_sample_ids)), 2),
    tp53_mean        = if (length(tp53_fin) > 0L) round(mean(tp53_fin), 4) else NA_real_,
    tp53_sd          = if (length(tp53_fin) > 1L) round(stats::sd(tp53_fin), 4) else NA_real_,
    tp53_median      = if (length(tp53_fin) > 0L) round(stats::median(tp53_fin), 4) else NA_real_,
    tp53_iqr         = if (length(tp53_fin) > 0L) round(stats::IQR(tp53_fin), 4) else NA_real_,
    stringsAsFactors = FALSE
  )

  message(sprintf("\n---------- Processing: %s | %s (n_stratum = %d, TP53 finite = %d) ----------",
                  ds_id, stratum_name, length(all_sample_ids), length(tp53_fin)))

  # --- 4a. Build and impute covariates once per (cohort, stratum) -----------
  cov_df <- data.frame(row.names = all_sample_ids, check.names = FALSE)

  if ("Sex" %in% names(meta_df)) {
    sex_raw <- clean_char_field(meta_df[all_sample_ids, "Sex"])
    sex_num <- rep(NA_real_, length(all_sample_ids))
    sex_num[tolower(sex_raw) %in% c("female", "f")] <- 0
    sex_num[tolower(sex_raw) %in% c("male",   "m")] <- 1
    cov_df$sex <- sex_num
  } else {
    cov_df$sex <- NA_real_
  }

  if ("Age" %in% names(meta_df)) {
    cov_df$age <- suppressWarnings(as.numeric(clean_char_field(meta_df[all_sample_ids, "Age"])))
  } else {
    cov_df$age <- NA_real_
  }

  if ("WES_purity" %in% names(pheno_df)) {
    cov_df$purity <- suppressWarnings(as.numeric(clean_char_field(pheno_df[all_sample_ids, "WES_purity"])))
  } else {
    cov_df$purity <- NA_real_
  }

  imp_res     <- impute_covariates(cov_df, ds_id = ds_id, stratum_name = stratum_name)
  cov_imputed <- imp_res$imputed_df
  imp_table   <- imp_res$imputation_table

  keep_cov <- vapply(cov_imputed, function(v) {
    fin <- v[is.finite(v)]
    length(fin) > 0L && length(unique(fin)) > 1L
  }, logical(1))
  cov_use <- cov_imputed[, keep_cov, drop = FALSE]
  cov_mat <- if (ncol(cov_use) > 0L) {
    m <- as.matrix(cov_use)
    storage.mode(m) <- "double"
    m
  } else {
    NULL
  }

  message(sprintf("  [Covariates] Retained: %s",
                  if (!is.null(cov_mat)) paste(colnames(cov_mat), collapse = ", ") else "none"))

  # --- 4b. Compute CSN_SCORE once per (cohort, stratum) ---------------------
  present_sub <- rownames(csn_mat)
  csn_res     <- build_csn_score(
    mat0                = csn_mat,
    subunits            = present_sub,
    combine_7AB         = TRUE,
    min_members         = MIN_CSN_MEMBERS_FOR_PCA,
    min_samples_pca     = MIN_SAMPLES_PER_PREDICTOR,
    min_samples_subunit = MIN_SAMPLES_PER_SUBUNIT,
    min_prop_subunit    = MIN_NONMISSING_PROP
  )
  csn_score_vec   <- csn_res$score
  pca_diag        <- cbind(data.frame(dataset = ds_id, stratum = stratum_name, stringsAsFactors = FALSE),
                           csn_res$diagnostics)
  csn_score_valid <- sum(is.finite(csn_score_vec))

  message(sprintf(
    "  [CSN_SCORE] Scored %d / %d samples | Subunits used (%d): %s | PC1=%.1f%%",
    csn_score_valid, length(csn_score_vec),
    pca_diag$n_subunits_used,
    ifelse(is.na(pca_diag$subunits_used), "none", pca_diag$subunits_used),
    ifelse(is.finite(pca_diag$pc1_var_explained_pct), pca_diag$pc1_var_explained_pct, NA_real_)
  ))

  # --- 4c. Assemble full canonical predictor vectors ------------------------
  predictor_list <- list()
  for (sub in present_sub) {
    v <- as.numeric(csn_mat[sub, ])
    names(v) <- all_sample_ids
    if (sum(is.finite(v)) >= MIN_SAMPLES_PER_PREDICTOR) {
      predictor_list[[sub]] <- v
    }
  }

  csn_score_available <- (csn_score_valid >= MIN_SAMPLES_PER_PREDICTOR)
  if (csn_score_available) {
    predictor_list[["CSN_SCORE"]] <- csn_score_vec
    for (sub in intersect(present_sub, names(predictor_list))) {
      predictor_list[[paste0("resid_", sub)]] <- predictor_list[[sub]]
    }
  }

  # Order predictors canonically
  active_preds <- intersect(PRED_ORDER_ALL, names(predictor_list))
  if (length(active_preds) == 0L) {
    message(sprintf("[%s|%s] No eligible predictors; skipping.", ds_id, stratum_name))
    return(list(results = NULL, imp_table = imp_table, pca_diag = pca_diag, qc_row = qc_row))
  }

  # Build binary TP53 mutation indicator for TP53_interaction (WT = 0, MUT = 1)
  tp53_mut_ind <- NULL
  if (identical(stratum_name, "TP53_interaction")) {
    tp53_mut_ind <- rep(NA_real_, length(all_sample_ids))
    names(tp53_mut_ind) <- all_sample_ids
    tp53_mut_ind[all_sample_ids %in% tp53_lists$TP53_WT]  <- 0
    tp53_mut_ind[all_sample_ids %in% tp53_lists$TP53_MUT] <- 1
  }

  # --- 4d. Fit partial correlation models for each predictor ----------------
  res_rows <- vector("list", length(active_preds))
  for (idx_p in seq_along(active_preds)) {
    pred_name <- active_preds[idx_p]
    is_resid  <- startsWith(pred_name, "resid_")
    pred_vec  <- predictor_list[[pred_name]]

    # Enforce per-arm sample threshold in TP53_interaction
    skip_arm <- FALSE
    if (identical(stratum_name, "TP53_interaction")) {
      ok_pred_arm <- is.finite(pred_vec) & is.finite(tp53_mut_ind)
      if (is_resid) ok_pred_arm <- ok_pred_arm & is.finite(csn_score_vec)
      n_arm_mut <- sum(ok_pred_arm & tp53_mut_ind == 1)
      n_arm_wt  <- sum(ok_pred_arm & tp53_mut_ind == 0)
      if (n_arm_mut < MIN_SAMPLES_PER_ARM || n_arm_wt < MIN_SAMPLES_PER_ARM) {
        skip_arm <- TRUE
      }
    }

    if (skip_arm) {
      fit_res <- list(
        partial_r = NA_real_, r_CI_lower = NA_real_, r_CI_upper = NA_real_,
        ols_beta = NA_real_, ols_se = NA_real_, t_statistic = NA_real_, p_value = NA_real_,
        spearman_rho = NA_real_, spearman_t_statistic = NA_real_, spearman_p_value = NA_real_,
        unadj_r = NA_real_, unadj_p_value = NA_real_,
        n_samples = 0L, n_mut = NA_integer_, n_wt = NA_integer_,
        n_covariates = NA_integer_, df = NA_integer_,
        covariates_used = NA_character_, model_formula = NA_character_
      )
    } else {
      fit_res <- fit_tp53_partial_correlation(
        pred_vec      = pred_vec,
        tp53_vec      = tp53_vec,
        stratum_name  = stratum_name,
        is_resid      = is_resid,
        csn_score_vec = csn_score_vec,
        cov_mat       = cov_mat,
        tp53_mut_ind  = tp53_mut_ind,
        min_n         = MIN_SAMPLES_CORR,
        min_tp53_arm  = MIN_TP53_PER_ARM,
        min_df        = MIN_DF_RES
      )
    }

    res_rows[[idx_p]] <- data.frame(
      dataset              = ds_id,
      stratum              = stratum_name,
      predictor            = pred_name,
      target_gene          = "TP53",
      target_ensembl       = cohort_obj$tp53_ensembl,
      partial_r            = fit_res$partial_r,
      r_CI_lower           = fit_res$r_CI_lower,
      r_CI_upper           = fit_res$r_CI_upper,
      ols_beta             = fit_res$ols_beta,
      ols_se               = fit_res$ols_se,
      t_statistic          = fit_res$t_statistic,
      p_value              = fit_res$p_value,
      spearman_rho         = fit_res$spearman_rho,
      spearman_t_statistic = fit_res$spearman_t_statistic,
      spearman_p_value     = fit_res$spearman_p_value,
      unadj_r              = fit_res$unadj_r,
      unadj_p_value        = fit_res$unadj_p_value,
      n_samples            = fit_res$n_samples,
      n_mut                = fit_res$n_mut,
      n_wt                 = fit_res$n_wt,
      n_covariates         = fit_res$n_covariates,
      df                   = fit_res$df,
      covariates_used      = fit_res$covariates_used,
      model_formula        = fit_res$model_formula,
      stringsAsFactors     = FALSE,
      check.names          = FALSE
    )
  }

  stratum_dt <- data.table::rbindlist(res_rows, use.names = TRUE)
  n_tested   <- sum(is.finite(stratum_dt$p_value))
  n_nom05    <- sum(is.finite(stratum_dt$p_value) & stratum_dt$p_value < 0.05)
  message(sprintf("  [%s|%s] Evaluable predictors: %d / %d | Nominal p < 0.05: %d",
                  ds_id, stratum_name, n_tested, nrow(stratum_dt), n_nom05))

  list(
    results   = stratum_dt,
    imp_table = imp_table,
    pca_diag  = pca_diag,
    qc_row    = qc_row
  )
}

# ==============================================================================
# Section 5: Execute Correlation Analysis Across All 10 CPTAC Cohorts & Strata
# ==============================================================================

message("\n======================================================================")
message("  CSN Subunits Protein Abundance vs TP53 Protein Abundance Correlation")
message("  Project root : ", BASE_DIR)
message("  Output dir   : ", OUT_ROOT)
message("  Cohorts      : ", paste(DATASETS, collapse = ", "))
message("  Strata       : ", paste(TP53_STRATA, collapse = ", "))
message("  Covariates   : Sex, Age, WES_purity (+ CSN_SCORE for resid_*)")
message("  Interaction  : Exact OLS FWL partial r (covariate-by-TP53 interaction for resid_*)")
message("  FDR scope    : ", FDR_SCOPE, " (cutoff < ", FDR_SIG_CUTOFF, ")")
message("======================================================================\n")

all_results  <- list()
all_imp_logs <- list()
all_pca_diag <- list()
all_qc_rows  <- list()

for (ds in DATASETS) {
  cohort_obj <- tryCatch(
    load_cohort_data(ds_id = ds),
    error = function(e) {
      message(sprintf("[%s] ERROR loading cohort data: %s", ds, conditionMessage(e)))
      NULL
    }
  )
  if (is.null(cohort_obj)) next

  if (ds %in% DS_SKIP_TP53_STRATIFICATION) {
    tp53_lists    <- NULL
    strata_to_run <- "TP53_all"
    message(sprintf("[%s] Skipping TP53 stratification (< %d samples in MUT or WT).",
                    ds, MIN_SAMPLES_PER_ARM))
  } else {
    tp53_lists    <- get_tp53_sample_lists(ds)
    strata_to_run <- TP53_STRATA
  }

  for (st in strata_to_run) {
    if (identical(st, "TP53_all")) {
      sample_sub <- NULL
    } else if (identical(st, "TP53_interaction")) {
      if (!is.null(tp53_lists) &&
          length(tp53_lists$TP53_MUT) >= MIN_SAMPLES_PER_ARM &&
          length(tp53_lists$TP53_WT)  >= MIN_SAMPLES_PER_ARM) {
        sample_sub <- union(tp53_lists$TP53_MUT, tp53_lists$TP53_WT)
      } else {
        message(sprintf("[%s|%s] Insufficient MUT or WT samples; skipping.", ds, st))
        next
      }
    } else if (!is.null(tp53_lists)) {
      sample_sub <- tp53_lists[[st]]
      if (is.null(sample_sub) || length(sample_sub) < MIN_SAMPLES_CORR) {
        message(sprintf("[%s|%s] Fewer than %d samples in stratum; skipping.",
                        ds, st, MIN_SAMPLES_CORR))
        next
      }
    } else {
      message(sprintf("[%s|%s] TP53 classification unavailable; skipping.", ds, st))
      next
    }

    run_out <- tryCatch(
      run_tp53_correlation_one_stratum(
        cohort_obj    = cohort_obj,
        stratum_name  = st,
        sample_subset = sample_sub,
        tp53_lists    = tp53_lists
      ),
      error = function(e) {
        message(sprintf("[%s|%s] ERROR: %s", ds, st, conditionMessage(e)))
        NULL
      }
    )

    if (!is.null(run_out)) {
      key <- paste(ds, st, sep = "|")
      if (!is.null(run_out$results))   all_results[[key]]  <- run_out$results
      if (!is.null(run_out$imp_table)) all_imp_logs[[key]] <- run_out$imp_table
      if (!is.null(run_out$pca_diag))  all_pca_diag[[key]] <- run_out$pca_diag
      if (!is.null(run_out$qc_row))    all_qc_rows[[key]]  <- run_out$qc_row
    }
  }
}

if (length(all_results) == 0L) {
  stop("No correlation results were generated across CPTAC cohorts.", call. = FALSE)
}

grand_dt <- data.table::rbindlist(all_results, use.names = TRUE, fill = TRUE)

# ==============================================================================
# Section 6: Benjamini-Hochberg Multiple Testing Correction (All Scopes)
# ==============================================================================

calc_bh_vec <- function(p_vec) {
  out <- rep(NA_real_, length(p_vec))
  ok  <- is.finite(p_vec)
  if (any(ok)) out[ok] <- stats::p.adjust(p_vec[ok], method = "BH")
  out
}

grand_dt[, BH_FDR_per_dataset_stratum := calc_bh_vec(p_value), by = .(dataset, stratum)]
grand_dt[, BH_FDR_per_dataset         := calc_bh_vec(p_value), by = .(dataset)]
grand_dt[, BH_FDR_global              := calc_bh_vec(p_value)]

grand_dt[, spearman_BH_FDR_per_dataset_stratum := calc_bh_vec(spearman_p_value), by = .(dataset, stratum)]
grand_dt[, spearman_BH_FDR_per_dataset         := calc_bh_vec(spearman_p_value), by = .(dataset)]

# Assign primary BH_FDR column according to FDR_SCOPE
if (identical(FDR_SCOPE, "per_stratum")) {
  grand_dt[, BH_FDR          := BH_FDR_per_dataset_stratum]
  grand_dt[, spearman_BH_FDR := spearman_BH_FDR_per_dataset_stratum]
} else if (identical(FDR_SCOPE, "per_heatmap")) {
  grand_dt[, BH_FDR          := BH_FDR_per_dataset]
  grand_dt[, spearman_BH_FDR := spearman_BH_FDR_per_dataset]
} else if (identical(FDR_SCOPE, "global")) {
  grand_dt[, BH_FDR          := BH_FDR_global]
  grand_dt[, spearman_BH_FDR := calc_bh_vec(spearman_p_value)]
} else {
  stop("Invalid FDR_SCOPE: '", FDR_SCOPE,
       "'. Choose one of 'per_stratum', 'per_heatmap', or 'global'.", call. = FALSE)
}

# Deterministic canonical ordering
grand_dt[, `:=`(
  ds_ord   = match(dataset, DATASETS),
  st_ord   = match(stratum, TP53_STRATA),
  pred_ord = match(predictor, PRED_ORDER_ALL)
)]
data.table::setorder(grand_dt, ds_ord, st_ord, pred_ord)
grand_dt[, c("ds_ord", "st_ord", "pred_ord") := NULL]

# Place key columns cleanly in front
front_cols <- c(
  "dataset", "stratum", "predictor", "target_gene", "target_ensembl",
  "partial_r", "r_CI_lower", "r_CI_upper", "ols_beta", "ols_se",
  "t_statistic", "p_value", "BH_FDR",
  "BH_FDR_per_dataset_stratum", "BH_FDR_per_dataset", "BH_FDR_global",
  "spearman_rho", "spearman_t_statistic", "spearman_p_value", "spearman_BH_FDR",
  "unadj_r", "unadj_p_value",
  "n_samples", "n_mut", "n_wt", "n_covariates", "df",
  "covariates_used", "model_formula"
)
data.table::setcolorder(grand_dt, c(intersect(front_cols, names(grand_dt)),
                                    setdiff(names(grand_dt), front_cols)))

per_ds_summary_dt <- grand_dt[, .(
  n_predictors_tested = sum(is.finite(p_value)),
  n_samples_max       = if (any(is.finite(n_samples))) as.integer(max(n_samples, na.rm = TRUE)) else NA_integer_,
  n_sig_p_0.05        = sum(is.finite(p_value) & p_value < 0.05),
  n_sig_FDR_0.05      = sum(is.finite(BH_FDR)  & BH_FDR  < FDR_SIG_CUTOFF),
  n_pos_FDR_0.05      = sum(is.finite(BH_FDR)  & BH_FDR  < FDR_SIG_CUTOFF & partial_r > 0),
  n_neg_FDR_0.05      = sum(is.finite(BH_FDR)  & BH_FDR  < FDR_SIG_CUTOFF & partial_r < 0),
  csn_score_r         = if (any(predictor == "CSN_SCORE" & is.finite(partial_r))) partial_r[predictor == "CSN_SCORE" & is.finite(partial_r)][1L] else NA_real_,
  csn_score_p         = if (any(predictor == "CSN_SCORE" & is.finite(p_value)))   p_value[predictor == "CSN_SCORE" & is.finite(p_value)][1L]     else NA_real_,
  csn_score_FDR       = if (any(predictor == "CSN_SCORE" & is.finite(BH_FDR)))    BH_FDR[predictor == "CSN_SCORE" & is.finite(BH_FDR)][1L]       else NA_real_
), by = .(dataset, stratum)]

# ==============================================================================
# Section 7: Pan-Cancer Meta-Analysis and MUT vs WT Comparison
# ==============================================================================

message("\n======================================================================")
message("  Running Pan-Cancer Meta-Analysis (DerSimonian-Laird RE Fisher's z)")
message("======================================================================\n")

meta_dt <- grand_dt[, run_combined_meta_one(.SD, min_ds = MIN_DATASETS_META),
                    by = .(stratum, predictor)]
meta_dt <- meta_dt[n_datasets >= MIN_DATASETS_META & is.finite(fisher_RE_meta_r)]

if (nrow(meta_dt) > 0L) {
  # BH FDR within stratum and across all 4 strata
  meta_dt[, `:=`(
    fisher_RE_BH_FDR_per_stratum   = calc_bh_vec(fisher_RE_p_value),
    fisher_FE_BH_FDR_per_stratum   = calc_bh_vec(fisher_FE_p_value),
    stouffer_BH_FDR_per_stratum    = calc_bh_vec(stouffer_p_value),
    spearman_RE_BH_FDR_per_stratum = calc_bh_vec(spearman_RE_p_value)
  ), by = .(stratum)]

  meta_dt[, `:=`(
    fisher_RE_BH_FDR_all_strata   = calc_bh_vec(fisher_RE_p_value),
    fisher_FE_BH_FDR_all_strata   = calc_bh_vec(fisher_FE_p_value),
    stouffer_BH_FDR_all_strata    = calc_bh_vec(stouffer_p_value),
    spearman_RE_BH_FDR_all_strata = calc_bh_vec(spearman_RE_p_value)
  )]

  if (identical(FDR_SCOPE, "per_stratum")) {
    meta_dt[, `:=`(
      fisher_RE_BH_FDR   = fisher_RE_BH_FDR_per_stratum,
      fisher_FE_BH_FDR   = fisher_FE_BH_FDR_per_stratum,
      stouffer_BH_FDR    = stouffer_BH_FDR_per_stratum,
      spearman_RE_BH_FDR = spearman_RE_BH_FDR_per_stratum
    )]
  } else {
    meta_dt[, `:=`(
      fisher_RE_BH_FDR   = fisher_RE_BH_FDR_all_strata,
      fisher_FE_BH_FDR   = fisher_FE_BH_FDR_all_strata,
      stouffer_BH_FDR    = stouffer_BH_FDR_all_strata,
      spearman_RE_BH_FDR = spearman_RE_BH_FDR_all_strata
    )]
  }

  # Append per-cohort partial_r and p_value columns for full traceability
  wide_cohort_dt <- data.table::dcast(
    grand_dt[is.finite(partial_r)],
    stratum + predictor ~ dataset,
    value.var = c("partial_r", "p_value")
  )
  meta_dt <- merge(meta_dt, wide_cohort_dt, by = c("stratum", "predictor"), all.x = TRUE)

  meta_dt[, `:=`(
    st_ord   = match(stratum, TP53_STRATA),
    pred_ord = match(predictor, PRED_ORDER_ALL)
  )]
  data.table::setorder(meta_dt, st_ord, pred_ord)
  meta_dt[, c("st_ord", "pred_ord") := NULL]

  meta_front <- c(
    "stratum", "predictor",
    "fisher_RE_meta_r", "fisher_RE_r_CI_lower", "fisher_RE_r_CI_upper",
    "fisher_RE_p_value", "fisher_RE_BH_FDR",
    "fisher_RE_BH_FDR_per_stratum", "fisher_RE_BH_FDR_all_strata",
    "fisher_RE_Z_score", "fisher_RE_z_mean", "fisher_RE_z_se",
    "het_Q", "het_Q_df", "het_Q_p_value", "het_I2_pct", "het_tau2",
    "fisher_FE_meta_r", "fisher_FE_r_CI_lower", "fisher_FE_r_CI_upper",
    "fisher_FE_p_value", "fisher_FE_BH_FDR", "fisher_FE_Z_score",
    "stouffer_Z_score", "stouffer_p_value", "stouffer_BH_FDR",
    "spearman_RE_meta_rho", "spearman_RE_Z_score", "spearman_RE_p_value",
    "spearman_RE_BH_FDR", "spearman_n_datasets",
    "weighted_mean_r", "mean_r", "sd_r",
    "n_datasets", "total_samples",
    "n_positive", "n_negative", "direction_consistency",
    "n_pos_sig_datasets", "pos_sig_datasets",
    "n_neg_sig_datasets", "neg_sig_datasets",
    "n_pos_fdr05_datasets", "n_neg_fdr05_datasets",
    "datasets"
  )
  data.table::setcolorder(meta_dt, c(intersect(meta_front, names(meta_dt)),
                                     sort(setdiff(names(meta_dt), meta_front))))

  for (st in TP53_STRATA) {
    st_m <- meta_dt[stratum == st]
    if (nrow(st_m) == 0L) next
    message(sprintf(
      "  [Meta|%s] Predictors: %d | Fisher-RE FDR<0.05: %d | Fisher-FE FDR<0.05: %d | Stouffer FDR<0.05: %d",
      st, nrow(st_m),
      sum(st_m$fisher_RE_BH_FDR < FDR_SIG_CUTOFF, na.rm = TRUE),
      sum(st_m$fisher_FE_BH_FDR < FDR_SIG_CUTOFF, na.rm = TRUE),
      sum(st_m$stouffer_BH_FDR  < FDR_SIG_CUTOFF, na.rm = TRUE)
    ))
  }
}

# Fisher r-to-z TP53_MUT vs TP53_WT comparison
diff_cohort_dt <- compare_tp53_mut_vs_wt_fisherz(grand_dt)
diff_meta_dt   <- NULL

if (!is.null(diff_cohort_dt) && nrow(diff_cohort_dt) > 0L) {
  valid_diff <- diff_cohort_dt[is.finite(fisher_z_diff) & is.finite(fisher_var_diff) & fisher_var_diff > 0]
  if (nrow(valid_diff) > 0L) {
    diff_meta_dt <- valid_diff[, {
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
    }, by = .(predictor)]

    diff_meta_dt <- diff_meta_dt[n_datasets >= MIN_DATASETS_META]
    if (nrow(diff_meta_dt) > 0L) {
      diff_meta_dt[, `:=`(
        meta_RE_BH_FDR = calc_bh_vec(meta_RE_p_value),
        meta_FE_BH_FDR = calc_bh_vec(meta_FE_p_value)
      )]
      diff_meta_dt[, pred_ord := match(predictor, PRED_ORDER_ALL)]
      data.table::setorder(diff_meta_dt, pred_ord)
      diff_meta_dt[, pred_ord := NULL]
    }
  }
}

# ==============================================================================
# Section 8: Per-Dataset Heatmaps
# ==============================================================================

message("\n======================================================================")
message("  Generating Per-Dataset TP53 Protein Correlation Heatmaps")
message("======================================================================\n")

for (ds in DATASETS) {
  ds_dt <- grand_dt[dataset == ds]
  if (nrow(ds_dt) == 0L) next

  ds_out_dir <- file.path(DIR_PER_DS, ds)
  dir.create(ds_out_dir, recursive = TRUE, showWarnings = FALSE)

  # Build concise per-stratum sample size summary for subtitle
  get_st_n <- function(st_key) {
    sub_s <- ds_dt[stratum == st_key & is.finite(partial_r)]
    if (nrow(sub_s) == 0L) return("NA")
    n_lo <- min(sub_s$n_samples, na.rm = TRUE)
    n_hi <- max(sub_s$n_samples, na.rm = TRUE)
    if (n_lo == n_hi) sprintf("n=%d", n_hi) else sprintf("n=%d-%d", n_lo, n_hi)
  }

  if (ds %in% DS_SKIP_TP53_STRATIFICATION) {
    n_summary <- sprintf("All: %s | MUT/WT/Interaction: not stratified (<%d per arm)",
                         get_st_n("TP53_all"), MIN_SAMPLES_PER_ARM)
  } else {
    n_summary <- sprintf("All: %s | MUT: %s | WT: %s | Int: %s",
                         get_st_n("TP53_all"), get_st_n("TP53_MUT"),
                         get_st_n("TP53_WT"),  get_st_n("TP53_interaction"))
  }

  message(sprintf("\n[%s] %s", ds, n_summary))

  for (vname in names(PRED_VARIANTS)) {
    vinfo <- PRED_VARIANTS[[vname]]
    ttl <- if (is.null(vinfo$label)) {
      sprintf("CSN Subunits vs TP53 Protein Abundance (%s)", ds)
    } else {
      sprintf("CSN Subunits vs TP53 Protein Abundance (%s | %s)", ds, vinfo$label)
    }
    sub_txt <- sprintf("%s | Fill: Partial Pearson r | * BH FDR < %.2f | Grey: NA",
                       n_summary, FDR_SIG_CUTOFF)
    cap_txt <- sprintf(
      "Adjusted for Sex, Age, WES_purity (+ CSN_SCORE for resid_*; covariate-by-TP53 interaction) | * BH FDR < %.2f (%s)",
      FDR_SIG_CUTOFF, FDR_SCOPE
    )

    plot_tp53_four_stratum_heatmap(
      plot_dt        = ds_dt,
      val_col        = "partial_r",
      fdr_col        = "BH_FDR",
      legend_title   = "Partial\nPearson r",
      title_txt      = ttl,
      subtitle_txt   = sub_txt,
      caption_txt    = cap_txt,
      out_dir        = ds_out_dir,
      base_bn        = paste0(ds, "_TP53_protein_correlation_heatmap", vinfo$suffix),
      pred_subset    = vinfo$preds,
      keep_all_preds = KEEP_ALL_PREDICTOR_COLS,
      is_corr_metric = TRUE,
      val_prefix     = "partial_r",
      fdr_prefix     = "BH_FDR",
      log_tag        = sprintf("[%s|%s]", ds, vname)
    )
  }
}

# ==============================================================================
# Section 9: Generate Pan-Cancer Meta-Analysis Heatmaps
# ==============================================================================

if (nrow(meta_dt) > 0L) {
  message("\n======================================================================")
  message("  Generating Pan-Cancer Meta-Analysis Heatmaps")
  message("======================================================================\n")

  get_meta_k <- function(st_key) {
    sub_m <- meta_dt[stratum == st_key & is.finite(fisher_RE_meta_r)]
    if (nrow(sub_m) == 0L) return("k=0")
    k_lo <- min(sub_m$n_datasets, na.rm = TRUE)
    k_hi <- max(sub_m$n_datasets, na.rm = TRUE)
    if (k_lo == k_hi) sprintf("k=%d", k_hi) else sprintf("k=%d-%d", k_lo, k_hi)
  }
  k_summary <- sprintf("Cohorts: All (%s) | MUT (%s) | WT (%s) | Int (%s)",
                       get_meta_k("TP53_all"), get_meta_k("TP53_MUT"),
                       get_meta_k("TP53_WT"),  get_meta_k("TP53_interaction"))

  # 9a. Primary Meta-Analysis Heatmap (Random-Effects Fisher r)
  for (vname in names(PRED_VARIANTS)) {
    vinfo <- PRED_VARIANTS[[vname]]
    ttl <- if (is.null(vinfo$label)) {
      "Pan-Cancer Meta-Analysis: CSN Subunits vs TP53 Protein Abundance"
    } else {
      sprintf("Pan-Cancer Meta-Analysis: CSN Subunits vs TP53 Protein Abundance (%s)", vinfo$label)
    }
    sub_txt <- sprintf("%s | Fill: Random-Effects Fisher meta r | * BH FDR < %.2f | Grey: NA",
                       k_summary, FDR_SIG_CUTOFF)
    cap_txt <- sprintf(
      "DerSimonian-Laird RE Fisher's z (exact partial variance 1/(df-1)) | * RE BH FDR < %.2f (%s)",
      FDR_SIG_CUTOFF, FDR_SCOPE
    )

    plot_tp53_four_stratum_heatmap(
      plot_dt        = meta_dt,
      val_col        = "fisher_RE_meta_r",
      fdr_col        = "fisher_RE_BH_FDR",
      legend_title   = "Meta r\n(RE)",
      title_txt      = ttl,
      subtitle_txt   = sub_txt,
      caption_txt    = cap_txt,
      out_dir        = DIR_META_HM,
      base_bn        = paste0("meta_TP53_protein_correlation_heatmap_fisher_RE", vinfo$suffix),
      pred_subset    = vinfo$preds,
      keep_all_preds = TRUE,
      is_corr_metric = TRUE,
      val_prefix     = "meta_r_RE",
      fdr_prefix     = "fdr_RE",
      log_tag        = sprintf("[Meta-RE|%s]", vname)
    )
  }

  # 9b. Sensitivity Meta-Analysis Heatmaps (Fixed-Effect r & Stouffer Z)
  if (isTRUE(GENERATE_META_SENSITIVITY_HEATMAPS)) {
    sens_specs <- list(
      fisher_FE = list(
        val_col      = "fisher_FE_meta_r",
        fdr_col      = "fisher_FE_BH_FDR",
        legend_title = "Meta r\n(FE)",
        sub_label    = "Fixed-Effect Fisher meta r",
        cap_label    = "Inverse-variance Fixed-Effect Fisher's z (exact 1/(df-1))",
        is_corr      = TRUE,
        val_prefix   = "meta_r_FE",
        fdr_prefix   = "fdr_FE"
      ),
      stouffer_Z = list(
        val_col      = "stouffer_Z_score",
        fdr_col      = "stouffer_BH_FDR",
        legend_title = "Stouffer\nZ-score",
        sub_label    = "Sample-size-weighted Liptak-Stouffer Z",
        cap_label    = "Sample-size-weighted Liptak-Stouffer Z-score (weights = sqrt(n))",
        is_corr      = FALSE,
        val_prefix   = "stouffer_Z",
        fdr_prefix   = "fdr_stouffer"
      )
    )

    for (sname in names(sens_specs)) {
      sp <- sens_specs[[sname]]
      for (vname in names(PRED_VARIANTS)) {
        vinfo <- PRED_VARIANTS[[vname]]
        ttl <- if (is.null(vinfo$label)) {
          sprintf("Pan-Cancer Meta-Analysis (%s): CSN Subunits vs TP53 Protein", sname)
        } else {
          sprintf("Pan-Cancer Meta-Analysis (%s): CSN Subunits vs TP53 Protein (%s)",
                  sname, vinfo$label)
        }
        sub_txt <- sprintf("%s | Fill: %s | * BH FDR < %.2f | Grey: NA",
                           k_summary, sp$sub_label, FDR_SIG_CUTOFF)
        cap_txt <- sprintf("%s | * BH FDR < %.2f (%s)", sp$cap_label, FDR_SIG_CUTOFF, FDR_SCOPE)

        plot_tp53_four_stratum_heatmap(
          plot_dt        = meta_dt,
          val_col        = sp$val_col,
          fdr_col        = sp$fdr_col,
          legend_title   = sp$legend_title,
          title_txt      = ttl,
          subtitle_txt   = sub_txt,
          caption_txt    = cap_txt,
          out_dir        = DIR_META_SEN,
          base_bn        = paste0("meta_TP53_protein_correlation_heatmap_", sname, vinfo$suffix),
          pred_subset    = vinfo$preds,
          keep_all_preds = TRUE,
          is_corr_metric = sp$is_corr,
          val_prefix     = sp$val_prefix,
          fdr_prefix     = sp$fdr_prefix,
          log_tag        = sprintf("[Meta-%s|%s]", sname, vname)
        )
      }
    }
  }
}

# ==============================================================================
# Section 10: Cross-Dataset Overview Heatmaps (Per Stratum: Cohorts + Meta Row)
# ==============================================================================

if (isTRUE(GENERATE_CROSS_DATASET_OVERVIEW)) {
  message("\n======================================================================")
  message("  Generating Cross-Dataset Overview Heatmaps (Per Stratum)")
  message("======================================================================\n")

  for (st in TP53_STRATA) {
    c_sub <- grand_dt[stratum == st]
    m_sub <- if (nrow(meta_dt) > 0L) meta_dt[stratum == st] else NULL
    if (nrow(c_sub) == 0L) next

    for (vname in names(PRED_VARIANTS)) {
      vinfo <- PRED_VARIANTS[[vname]]
      plot_cross_dataset_overview_heatmap(
        cohort_sub_dt = c_sub,
        meta_sub_dt   = m_sub,
        stratum_name  = st,
        out_dir       = DIR_OVERVIEW,
        base_bn       = paste0("cross_dataset_", st, "_TP53_protein_correlation_heatmap", vinfo$suffix),
        pred_subset   = vinfo$preds,
        variant_lbl   = vinfo$label
      )
    }
  }
}

# ==============================================================================
# Section 11: Export Tables, Logs, and Master Excel Workbook
# ==============================================================================

message("\n======================================================================")
message("  Exporting Master Data Tables and Audit Logs")
message("======================================================================\n")

data.table::fwrite(
  grand_dt,
  file.path(DIR_TABLES, "ALL_datasets_ALL_strata_TP53_protein_correlation.csv")
)
data.table::fwrite(
  per_ds_summary_dt,
  file.path(DIR_TABLES, "ALL_datasets_ALL_strata_TP53_protein_correlation_summary.csv")
)

if (nrow(meta_dt) > 0L) {
  data.table::fwrite(
    meta_dt,
    file.path(DIR_TABLES, "META_ALL_strata_TP53_protein_correlation.csv")
  )
}

if (!is.null(diff_cohort_dt) && nrow(diff_cohort_dt) > 0L) {
  data.table::fwrite(
    diff_cohort_dt,
    file.path(DIR_TABLES, "ALL_datasets_TP53_MUT_vs_WT_FisherZ_diff.csv")
  )
}
if (!is.null(diff_meta_dt) && nrow(diff_meta_dt) > 0L) {
  data.table::fwrite(
    diff_meta_dt,
    file.path(DIR_TABLES, "META_TP53_MUT_vs_WT_FisherZ_diff.csv")
  )
}

qc_dt <- if (length(all_qc_rows) > 0L) {
  dt <- data.table::rbindlist(all_qc_rows, use.names = TRUE, fill = TRUE)
  data.table::fwrite(dt, file.path(DIR_TABLES, "TP53_protein_cohort_coverage_QC.csv"))
  dt
} else {
  NULL
}

imp_dt <- if (length(all_imp_logs) > 0L) {
  dt <- data.table::rbindlist(all_imp_logs, use.names = TRUE, fill = TRUE)
  data.table::fwrite(dt, file.path(DIR_TABLES, "ALL_datasets_ALL_strata_covariate_imputation_log.csv"))
  dt
} else {
  NULL
}

pca_dt <- if (length(all_pca_diag) > 0L) {
  dt <- data.table::rbindlist(all_pca_diag, use.names = TRUE, fill = TRUE)
  data.table::fwrite(dt, file.path(DIR_TABLES, "ALL_datasets_ALL_strata_CSN_SCORE_PCA_diagnostics.csv"))
  dt
} else {
  NULL
}

# Build wide Meta-Analysis Source Data sheet for Excel
meta_wide_sheet <- if (nrow(meta_dt) > 0L) {
  w <- build_wide_source_data(
    sub_dt        = meta_dt,
    row_col       = "stratum",
    row_order     = TP53_STRATA,
    present_preds = PRED_ORDER_ALL,
    val_col       = "fisher_RE_meta_r",
    fdr_col       = "fisher_RE_BH_FDR",
    val_prefix    = "meta_r_RE",
    fdr_prefix    = "fdr_RE"
  )
  w[, stratum_label := unname(STRATUM_DISPLAY_LABELS[stratum])]
  data.table::setcolorder(w, c("stratum", "stratum_label",
                               setdiff(names(w), c("stratum", "stratum_label"))))
  w
} else {
  NULL
}

xlsx_path <- file.path(DIR_TABLES, "CSN_subunits_TP53_protein_correlation_master_summary.xlsx")
write_styled_xlsx(
  sheets_list = list(
    Meta_Analysis_All_Strata      = meta_dt,
    Meta_Wide_RE_r_and_FDR        = meta_wide_sheet,
    Per_Dataset_All_Strata        = grand_dt,
    Per_Dataset_Summary           = per_ds_summary_dt,
    TP53_MUT_vs_WT_FisherZ_Meta   = diff_meta_dt,
    TP53_MUT_vs_WT_FisherZ_Cohort = diff_cohort_dt,
    TP53_Protein_Cohort_QC        = qc_dt,
    CSN_SCORE_PCA_Diagnostics     = pca_dt,
    Covariate_Imputation_Log      = imp_dt
  ),
  out_path = xlsx_path
)
message(sprintf("Master Excel workbook saved: %s", xlsx_path))

# ==============================================================================
# Section 12: Reproducibility Record
# ==============================================================================

session_file <- file.path(OUT_ROOT, "sessionInfo.txt")
writeLines(
  c(
    paste("Run date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste("Project root:", BASE_DIR),
    paste("Output directory:", OUT_ROOT),
    sprintf("Target: TP53 tumor protein abundance (%s)", unname(symbol_to_ensembl["TP53"])),
    sprintf("Strata: %s | Unstratified cohorts: %s",
            paste(TP53_STRATA, collapse = ", "),
            paste(DS_SKIP_TP53_STRATIFICATION, collapse = ", ")),
    sprintf("Thresholds: MIN_SAMPLES_CORR=%d | MIN_SAMPLES_PER_ARM=%d | MIN_TP53_PER_ARM=%d | MIN_DF_RES=%d | MIN_DATASETS_META=%d",
            MIN_SAMPLES_CORR, MIN_SAMPLES_PER_ARM, MIN_TP53_PER_ARM, MIN_DF_RES, MIN_DATASETS_META),
    sprintf("FDR_SCOPE = %s | FDR_SIG_CUTOFF = %.2f | Palette = %s",
            FDR_SCOPE, FDR_SIG_CUTOFF, HM_COLORSET),
    "Methods: Exact FWL partial Pearson correlation (OLS interaction partial r for TP53_interaction with covariate-by-TP53 adjustment for resid_*) + DerSimonian-Laird RE Fisher's z meta-analysis (exact 1/(df-1) variance) + Fixed-Effect Fisher's z + Liptak-Stouffer Z + Spearman RE sensitivity + Companion Fisher r-to-z MUT vs WT difference",
    "",
    utils::capture.output(utils::sessionInfo())
  ),
  session_file
)

message("\n======================================================================")
message("  TP53 Protein Abundance Correlation & Meta-Analysis Pipeline Complete!")
message("  Output directory: ", OUT_ROOT)
message("======================================================================\n")
