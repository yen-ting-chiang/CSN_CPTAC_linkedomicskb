################################################################################
# CSN Subunits Phosphosite Differential Abundance (Host-Protein-Adjusted Linear Model)
#
# Input : CPTAC tumor phosphoproteomics, proteomics (CSN predictors & host protein), clinical metadata, and TP53 status (10 cohorts).
# Method: Per-site host-protein-adjusted linear regression with empirical Bayes variance moderation across CSN predictors and TP53 strata.
# Output: Per-cohort DPS CSV tables, PCA/VIF diagnostics, and summary tables.
################################################################################

# ==============================================================================
# Section 0: Package Verification and Loading
# ==============================================================================

required_cran <- c("data.table", "dplyr")
required_bioc <- c("limma", "AnnotationDbi", "org.Hs.eg.db")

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

# Load Bioconductor annotation packages before dplyr to avoid verb masking
suppressPackageStartupMessages({
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(limma)
  library(data.table)
  library(dplyr)
})

# ==============================================================================
# Section 1: Portable Path Resolution and Global Configuration
# ==============================================================================

#' Resolve project root directory portably across macOS, Windows, and Linux
resolve_base_path <- function() {
  is_project_root <- function(dir_path) {
    file.exists(file.path(
      dir_path, "BRCA",
      "BRCA_proteomics_gene_abundance_log2_reference_intensity_normalized_Tumor.txt"
    )) &&
      file.exists(file.path(
        dir_path, "BRCA",
        "BRCA_phospho_site_abundance_log2_reference_intensity_normalized_Tumor.txt"
      ))
  }

  # 1. Current working directory (e.g., opened via .Rproj or setwd())
  if (is_project_root(getwd())) {
    return(normalizePath(getwd(), winslash = "/"))
  }

  # 2. Script directory when invoked via `Rscript CSN_subunits_...R`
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
    "Could not locate CPTAC proteomics and phosphoproteomics directories ",
    "relative to current working directory (", getwd(), "). Please open ",
    "CSN_CPTAC_linkedomicskb.Rproj or setwd() to the project root before ",
    "running this script.",
    call. = FALSE
  )
}

# Execution and combined-table export toggles
RE_RUN_MAIN_ANALYSIS        <- TRUE
EXPORT_PER_DATASET_COMBINED <- TRUE
EXPORT_PER_STRATUM_COMBINED <- FALSE
EXPORT_GRAND_COMBINED       <- FALSE

BASE_DIR <- resolve_base_path()
OUT_ROOT <- file.path(BASE_DIR, "CSN_subunits_phosphoprotein_abundance_limma_DPS")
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

# TP53 stratification strata
TP53_STRATA <- c("TP53_all", "TP53_MUT", "TP53_WT", "TP53_interaction")

# Cohorts excluded from TP53 stratification (< 10 MUT or WT samples)
DS_SKIP_TP53_STRATIFICATION <- c("CCRCC", "LSCC", "OV")

# Filtering and modeling thresholds
MIN_SAMPLES_PER_PREDICTOR <- 10L  # minimum valid samples for a predictor
MIN_SAMPLES_PER_ARM       <- 10L  # min samples per TP53 arm
MIN_SAMPLES_PER_SITE      <- 10L  # min non-NA per site
MIN_NONMISSING_PROP       <- 0.30 # min non-NA proportion
MIN_SITE_SAMPLES_PER_ARM  <- 5L   # min non-NA per TP53 arm
MIN_CSN_MEMBERS_FOR_PCA   <- 5L   # min CSN subunits for PCA

# Validate required input files upfront
prot_paths <- setNames(
  file.path(
    BASE_DIR, DATASETS,
    paste0(DATASETS, "_proteomics_gene_abundance_log2_reference_intensity_normalized_Tumor.txt")
  ),
  DATASETS
)
phospho_paths <- setNames(
  file.path(
    BASE_DIR, DATASETS,
    paste0(DATASETS, "_phospho_site_abundance_log2_reference_intensity_normalized_Tumor.txt")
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

if (RE_RUN_MAIN_ANALYSIS) {
  missing_inputs <- c(
    prot_paths[!file.exists(prot_paths)],
    phospho_paths[!file.exists(phospho_paths)],
    meta_paths[!file.exists(meta_paths)],
    pheno_paths[!file.exists(pheno_paths)],
    tp53_paths[!file.exists(tp53_paths)]
  )
  if (length(missing_inputs) > 0L) {
    stop(
      "Missing required input file(s):\n  ",
      paste(missing_inputs, collapse = "\n  "),
      call. = FALSE
    )
  }
}

# ==============================================================================
# Section 2: Ensembl-to-Symbol Annotation via org.Hs.eg.db
# ==============================================================================

message("[Mapping] Building comprehensive Ensembl gene ID to HGNC symbol mapping ...")

all_ensembl_map <- suppressMessages(AnnotationDbi::select(
  org.Hs.eg.db,
  keys    = AnnotationDbi::keys(org.Hs.eg.db, keytype = "ENSEMBL"),
  columns = c("ENSEMBL", "SYMBOL", "GENETYPE"),
  keytype = "ENSEMBL"
))
all_ensembl_map <- all_ensembl_map[!is.na(all_ensembl_map$SYMBOL), ]

# For 1:many Ensembl-to-Symbol mappings, prefer canonical protein-coding symbols
is_pc_row      <- !is.na(all_ensembl_map$GENETYPE) & (all_ensembl_map$GENETYPE == "protein-coding")
is_loc_row     <- grepl("^LOC[0-9]+$", all_ensembl_map$SYMBOL)
is_readthrough <- grepl("-", all_ensembl_map$SYMBOL, fixed = TRUE)
all_ensembl_map <- all_ensembl_map[order(!is_pc_row, is_loc_row, is_readthrough, all_ensembl_map$SYMBOL), ]
all_ensembl_map <- all_ensembl_map[!duplicated(all_ensembl_map$ENSEMBL), ]

ensembl_to_symbol <- setNames(all_ensembl_map$SYMBOL, all_ensembl_map$ENSEMBL)
message(sprintf("[Mapping] Built mapping for %d Ensembl IDs to gene symbols",
                length(ensembl_to_symbol)))

# Cross-verify CSN subunit Ensembl IDs against canonical GRCh38 references
csn_ensembl_map <- suppressMessages(AnnotationDbi::select(
  org.Hs.eg.db,
  keys    = CSN_SUBUNITS,
  columns = c("SYMBOL", "ENSEMBL"),
  keytype = "SYMBOL"
))
csn_ensembl_map <- csn_ensembl_map[!is.na(csn_ensembl_map$ENSEMBL), ]
csn_ensembl_map <- csn_ensembl_map[!duplicated(csn_ensembl_map$SYMBOL), ]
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

#' Impute missing covariates (Sex: mode; Age & Purity: median)
impute_covariates <- function(cov_df) {
  log_entries <- list()

  # Sex: numeric binary (Female = 0, Male = 1)
  if ("sex" %in% names(cov_df)) {
    n_miss  <- sum(is.na(cov_df$sex))
    n_total <- nrow(cov_df)
    if (n_miss > 0L && n_miss < n_total) {
      tbl <- sort(table(cov_df$sex), decreasing = TRUE)
      mode_num <- as.numeric(names(tbl)[1])
      mode_lbl <- ifelse(mode_num == 0, "Female (0)", "Male (1)")
      cov_df$sex[is.na(cov_df$sex)] <- mode_num
      log_entries[["sex"]] <- sprintf(
        "Imputed %d / %d missing Sex values with mode = %s",
        n_miss, n_total, mode_lbl
      )
    } else if (n_miss == n_total) {
      log_entries[["sex"]] <- "All Sex values missing; column will be dropped"
    } else {
      log_entries[["sex"]] <- sprintf("No missing Sex values (%d samples)", n_total)
    }
  }

  # Age: continuous numeric; impute with median
  if ("age" %in% names(cov_df)) {
    n_miss  <- sum(is.na(cov_df$age))
    n_total <- nrow(cov_df)
    if (n_miss > 0L && n_miss < n_total) {
      med_val <- stats::median(cov_df$age, na.rm = TRUE)
      cov_df$age[is.na(cov_df$age)] <- med_val
      log_entries[["age"]] <- sprintf(
        "Imputed %d / %d missing Age values with median = %.1f",
        n_miss, n_total, med_val
      )
    } else if (n_miss == n_total) {
      log_entries[["age"]] <- "All Age values missing; column will be dropped"
    } else {
      log_entries[["age"]] <- sprintf("No missing Age values (%d samples)", n_total)
    }
  }

  # Tumor purity (WES_purity): continuous numeric; impute with median
  if ("purity" %in% names(cov_df)) {
    n_miss  <- sum(is.na(cov_df$purity))
    n_total <- nrow(cov_df)
    if (n_miss > 0L && n_miss < n_total) {
      med_val <- stats::median(cov_df$purity, na.rm = TRUE)
      cov_df$purity[is.na(cov_df$purity)] <- med_val
      log_entries[["purity"]] <- sprintf(
        "Imputed %d / %d missing WES_purity values with median = %.4f",
        n_miss, n_total, med_val
      )
    } else if (n_miss == n_total) {
      log_entries[["purity"]] <- "All WES_purity values missing; column will be dropped"
    } else {
      log_entries[["purity"]] <- sprintf("No missing WES_purity values (%d samples)", n_total)
    }
  }

  list(imputed_df = cov_df, imputation_log = log_entries)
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

#' Compute CSN_SCORE (PCA PC1 of z-scored CSN subunit protein abundances)
build_csn_score <- function(mat0,
                            subunits            = CSN_SUBUNITS,
                            combine_7AB         = TRUE,
                            min_members         = MIN_CSN_MEMBERS_FOR_PCA,
                            min_samples_pca     = MIN_SAMPLES_PER_PREDICTOR,
                            min_samples_subunit = MIN_SAMPLES_PER_SITE,
                            min_prop_subunit    = MIN_NONMISSING_PROP) {
  sam_names <- colnames(mat0)
  s_na <- setNames(rep(NA_real_, ncol(mat0)), sam_names)
  present <- intersect(subunits, rownames(mat0))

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

  enough_sam <- colSums(is.finite(sub_mat[used_sub, , drop = FALSE])) >= min_members
  keep_sam   <- sam_names[enough_sam]

  if (length(keep_sam) < min_samples_pca) {
    empty_diag$n_subunits_used   <- length(used_sub)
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

  # Standardize CSN_SCORE to mean 0, SD 1 across cohort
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

#' Compute VIF for target coefficient (mean-centering continuous predictors)
compute_target_vif <- function(design_df, form_str, coef_name, center_continuous = TRUE) {
  df_use <- design_df
  if (isTRUE(center_continuous)) {
    for (col_nm in intersect(c("csn_abundance", "csn_score_cov"), names(df_use))) {
      v <- df_use[[col_nm]]
      if (is.numeric(v) && all(is.finite(v))) {
        df_use[[col_nm]] <- v - mean(v)
      }
    }
  }
  dm <- tryCatch(stats::model.matrix(stats::as.formula(form_str), data = df_use),
                 error = function(e) NULL)
  if (is.null(dm) || !(coef_name %in% colnames(dm))) return(NA_real_)
  non_int <- setdiff(colnames(dm), "(Intercept)")
  if (length(non_int) < 2L || !(coef_name %in% non_int)) return(1.0)
  y_col <- dm[, coef_name]
  X_oth <- dm[, setdiff(colnames(dm), coef_name), drop = FALSE]
  sst   <- sum((y_col - mean(y_col))^2)
  if (!is.finite(sst) || sst <= 0) return(Inf)
  fit_v <- stats::lm.fit(x = X_oth, y = y_col)
  r2    <- 1 - sum(fit_v$residuals^2) / sst
  if (!is.finite(r2) || r2 >= 1) return(Inf)
  1 / (1 - max(0, r2))
}

#' Fit per-site host-protein-adjusted linear regression with limma::squeezeVar
fit_persite_lm_squeezevar <- function(phospho_sub,
                                  prot_sub_all,
                                  prot_idx_sub,
                                  valid_mask,
                                  design_mat,
                                  coef_name) {
  if (!(coef_name %in% colnames(design_mat))) {
    return(NULL)
  }

  X_nuis         <- design_mat[, colnames(design_mat) != coef_name, drop = FALSE]
  x_target       <- as.numeric(design_mat[, coef_name])
  n_nuis         <- ncol(X_nuis)
  host_col_idx   <- n_nuis + 1L
  target_col_idx <- n_nuis + 2L

  n_sites       <- nrow(phospho_sub)
  site_ids      <- rownames(phospho_sub)
  beta_vec      <- rep(NA_real_, n_sites)
  u_vec         <- rep(NA_real_, n_sites)
  s2_vec        <- rep(NA_real_, n_sites)
  df_res_vec    <- rep(NA_real_, n_sites)
  amean_vec     <- rep(NA_real_, n_sites)
  host_beta_vec <- rep(NA_real_, n_sites)
  host_p_vec    <- rep(NA_real_, n_sites)

  for (i in seq_len(n_sites)) {
    ok  <- which(valid_mask[i, ])
    n_i <- length(ok)
    if (n_i < 3L) next

    y_i <- phospho_sub[i, ok]
    sd_y <- stats::sd(y_i)
    if (!is.finite(sd_y) || sd_y == 0) next

    h_i <- prot_sub_all[prot_idx_sub[i], ok]
    Xi  <- cbind(X_nuis[ok, , drop = FALSE], h_i, x_target[ok])

    fit_i <- stats::.lm.fit(Xi, y_i)
    r     <- fit_i$rank
    df_i  <- n_i - r
    if (df_i < 1L || r < 2L) next

    piv  <- fit_i$pivot[seq_len(r)]
    pt_t <- match(target_col_idx, piv)
    if (is.na(pt_t)) next

    R_inv <- tryCatch(
      chol2inv(fit_i$qr[seq_len(r), seq_len(r), drop = FALSE]),
      error = function(e) NULL
    )
    if (is.null(R_inv)) next

    u_t2 <- R_inv[pt_t, pt_t]
    if (!is.finite(u_t2) || u_t2 <= 0) next

    s2_i <- sum(fit_i$residuals^2) / df_i
    if (!is.finite(s2_i) || s2_i < 0) next

    beta_vec[i]   <- fit_i$coefficients[pt_t]
    u_vec[i]      <- sqrt(u_t2)
    s2_vec[i]     <- s2_i
    df_res_vec[i] <- as.numeric(df_i)
    amean_vec[i]  <- mean(y_i)

    pt_h <- match(host_col_idx, piv)
    if (!is.na(pt_h)) {
      hb   <- fit_i$coefficients[pt_h]
      u_h2 <- R_inv[pt_h, pt_h]
      host_beta_vec[i] <- hb
      if (is.finite(u_h2) && u_h2 > 0 && s2_i > 0) {
        t_h <- hb / sqrt(s2_i * u_h2)
        host_p_vec[i] <- 2 * stats::pt(-abs(t_h), df = df_i)
      }
    }
  }

  est <- which(
    is.finite(beta_vec) &
      is.finite(u_vec) & (u_vec > 0) &
      is.finite(s2_vec) & (s2_vec >= 0) &
      is.finite(df_res_vec) & (df_res_vec >= 1) &
      is.finite(amean_vec)
  )
  if (length(est) == 0L) {
    return(NULL)
  }

  # Empirical Bayes variance moderation (intensity-trended, robust)
  use_trend <- length(est) >= 10L
  eb <- tryCatch(
    limma::squeezeVar(
      var       = s2_vec[est],
      df        = df_res_vec[est],
      covariate = if (use_trend) amean_vec[est] else NULL,
      robust    = TRUE
    ),
    error = function(e) {
      warning("squeezeVar(covariate=AveExpr, robust=TRUE) failed (",
              conditionMessage(e), "); retrying without intensity trend.",
              call. = FALSE)
      limma::squeezeVar(var = s2_vec[est], df = df_res_vec[est], robust = TRUE)
    }
  )

  s2_post  <- as.numeric(eb$var.post)
  s2_prior <- as.numeric(eb$var.prior)
  df_prior <- as.numeric(eb$df.prior)
  if (length(df_prior) == 1L) {
    df_prior <- rep(df_prior, length(est))
  }
  if (length(s2_prior) == 1L) {
    s2_prior <- rep(s2_prior, length(est))
  }

  df_res_est <- df_res_vec[est]
  df_pooled  <- sum(df_res_est, na.rm = TRUE)
  df_total   <- pmin(df_res_est + df_prior, df_pooled)

  beta_est <- beta_vec[est]
  u_est    <- u_vec[est]
  t_mod    <- ifelse(is.finite(s2_post) & s2_post > 0,
                     beta_est / (u_est * sqrt(s2_post)),
                     NA_real_)
  p_mod    <- 2 * stats::pt(-abs(t_mod), df = df_total)

  # Empirical Bayes log-odds (B-statistic), matching limma::eBayes()
  b_stat <- rep(NA_real_, length(est))
  ok_b   <- is.finite(t_mod) & is.finite(u_est) & is.finite(df_total) & (df_total > 0)
  if (any(ok_b)) {
    prop_b       <- 0.01
    med_s2_prior <- stats::median(s2_prior[is.finite(s2_prior) & s2_prior > 0], na.rm = TRUE)
    if (is.finite(med_s2_prior) && med_s2_prior > 0) {
      var_prior_lim <- c(0.1, 4)^2 / med_s2_prior
      v0 <- tryCatch(
        limma::tmixture.vector(t_mod[ok_b], u_est[ok_b], df_total[ok_b], prop_b, var_prior_lim),
        error = function(e) NA_real_
      )
      if (!is.finite(v0) || v0 <= 0) {
        v0 <- 1 / med_s2_prior
      }
      r_b    <- (u_est[ok_b]^2 + v0) / (u_est[ok_b]^2)
      t2_b   <- t_mod[ok_b]^2
      dfp_b  <- df_prior[ok_b]
      dft_b  <- df_total[ok_b]
      inf_b  <- dfp_b > 1e6
      kern_b <- numeric(length(t2_b))
      if (any(inf_b)) {
        kern_b[inf_b] <- t2_b[inf_b] * (1 - 1 / r_b[inf_b]) / 2
      }
      if (any(!inf_b)) {
        nf <- !inf_b
        kern_b[nf] <- (1 + dft_b[nf]) / 2 *
          log((t2_b[nf] + dft_b[nf]) / (t2_b[nf] / r_b[nf] + dft_b[nf]))
      }
      b_stat[ok_b] <- log(prop_b / (1 - prop_b)) - log(r_b) / 2 + kern_b
    }
  }

  out_df <- data.frame(
    phospho_site_id      = site_ids[est],
    logFC                = beta_est,
    AveExpr              = amean_vec[est],
    t_statistic          = t_mod,
    p_value              = p_mod,
    B_statistic          = b_stat,
    host_protein_beta    = host_beta_vec[est],
    host_protein_p_value = host_p_vec[est],
    df_residual          = df_res_est,
    df_prior             = df_prior,
    df_total             = df_total,
    s2_post              = s2_post,
    stringsAsFactors     = FALSE
  )

  # Drop any site where moderation yielded non-finite statistics
  fin_mod <- is.finite(out_df$logFC) & is.finite(out_df$t_statistic) & is.finite(out_df$p_value)
  out_df[fin_mod, , drop = FALSE]
}

# ==============================================================================
# Section 4: Main Analysis Function (One Cohort x One TP53 Stratum)
# ==============================================================================

run_limma_dps_one_dataset <- function(
    ds_id,
    stratum        = "TP53_all",
    sample_subset  = NULL,
    tp53_lists     = NULL,
    base_dir       = BASE_DIR,
    out_root       = OUT_ROOT,
    subunits       = CSN_SUBUNITS,
    ens2sym        = ensembl_to_symbol,
    sym2ens        = symbol_to_ensembl,
    min_n_pred     = MIN_SAMPLES_PER_PREDICTOR,
    min_n_arm      = MIN_SAMPLES_PER_ARM,
    min_n_site     = MIN_SAMPLES_PER_SITE,
    min_prop       = MIN_NONMISSING_PROP,
    min_site_arm   = MIN_SITE_SAMPLES_PER_ARM,
    export_ds_comb = EXPORT_PER_DATASET_COMBINED,
    return_full    = (EXPORT_PER_STRATUM_COMBINED || EXPORT_GRAND_COMBINED)
) {

  ds_dir <- file.path(base_dir, ds_id)
  ds_out <- file.path(out_root, stratum, ds_id)
  dir.create(ds_out, recursive = TRUE, showWarnings = FALSE)

  message(sprintf("\n========== Processing dataset: %s | Stratum: %s ==========",
                  ds_id, stratum))

  # --- 4a. Read proteomics matrix (for predictors & phospho normalization) --

  prot_file <- file.path(
    ds_dir,
    paste0(ds_id, "_proteomics_gene_abundance_log2_reference_intensity_normalized_Tumor.txt")
  )
  if (!file.exists(prot_file)) {
    message(sprintf("[%s|%s] Proteomics file not found: %s",
                    ds_id, stratum, basename(prot_file)))
    return(invisible(NULL))
  }

  prot_dt <- data.table::fread(prot_file, header = TRUE, check.names = FALSE)
  prot_idx_col          <- names(prot_dt)[1]
  prot_ensembl_ids_raw  <- as.character(prot_dt[[prot_idx_col]])
  prot_ensembl_ids_base <- sub("\\.[0-9]+$", "", prot_ensembl_ids_raw)
  prot_sample_ids       <- setdiff(names(prot_dt), prot_idx_col)

  prot_mat <- as.matrix(prot_dt[, ..prot_sample_ids])
  rownames(prot_mat) <- prot_ensembl_ids_raw
  storage.mode(prot_mat) <- "double"

  # Sanitize non-finite values (-Inf, Inf, NaN) in raw proteomics matrix
  n_nonfin_prot <- sum(!is.na(prot_mat) & !is.finite(prot_mat))
  if (n_nonfin_prot > 0L) {
    message(sprintf("[%s|%s] Coerced %d non-finite value(s) in raw proteomics matrix to NA",
                    ds_id, stratum, n_nonfin_prot))
    prot_mat[!is.finite(prot_mat)] <- NA_real_
  }

  prot_base_to_row <- setNames(seq_along(prot_ensembl_ids_base), prot_ensembl_ids_base)
  prot_base_to_row <- prot_base_to_row[!duplicated(names(prot_base_to_row))]

  message(sprintf("[%s|%s] Proteomics matrix: %d proteins x %d samples",
                  ds_id, stratum, nrow(prot_mat), ncol(prot_mat)))

  # --- 4b. Read phosphoproteomics matrix and sanitize non-finite cells ------

  phospho_file <- file.path(
    ds_dir,
    paste0(ds_id, "_phospho_site_abundance_log2_reference_intensity_normalized_Tumor.txt")
  )
  if (!file.exists(phospho_file)) {
    message(sprintf("[%s|%s] Phospho site file not found: %s",
                    ds_id, stratum, basename(phospho_file)))
    return(invisible(NULL))
  }

  phospho_dt <- data.table::fread(phospho_file, header = TRUE, check.names = FALSE)
  phospho_idx_col <- names(phospho_dt)[1]
  phospho_ids_raw <- as.character(phospho_dt[[phospho_idx_col]])

  # Parse phosphosite IDs (ensembl_gene|ensembl_protein|site|15mer|multiplicity)
  id_parts          <- data.table::tstrsplit(phospho_ids_raw, "|", fixed = TRUE)
  phospho_gene_ids  <- as.character(id_parts[[1]])
  phospho_gene_base <- sub("\\.[0-9]+$", "", phospho_gene_ids)
  phospho_site_lbl  <- if (length(id_parts) >= 3L) as.character(id_parts[[3]]) else rep(NA_character_, length(phospho_ids_raw))
  phospho_flanking  <- if (length(id_parts) >= 4L) toupper(trimws(as.character(id_parts[[4]]))) else rep(NA_character_, length(phospho_ids_raw))

  phospho_gene_symbols <- unname(ens2sym[phospho_gene_base])
  miss_sym <- is.na(phospho_gene_symbols)
  phospho_gene_symbols[miss_sym] <- phospho_gene_ids[miss_sym]

  phospho_sample_ids <- setdiff(names(phospho_dt), phospho_idx_col)
  common_samples     <- intersect(phospho_sample_ids, prot_sample_ids)

  if (length(common_samples) < min_n_pred) {
    message(sprintf("[%s|%s] Only %d common samples between phospho and proteomics (need >= %d), skip",
                    ds_id, stratum, length(common_samples), min_n_pred))
    return(invisible(NULL))
  }

  phospho_mat <- as.matrix(phospho_dt[, ..common_samples])
  rownames(phospho_mat) <- phospho_ids_raw
  storage.mode(phospho_mat) <- "double"

  # Coerce non-finite entries (-Inf/Inf) to NA before filtering and modeling
  n_nonfin_phospho <- sum(!is.na(phospho_mat) & !is.finite(phospho_mat))
  if (n_nonfin_phospho > 0L) {
    n_nonfin_rows <- sum(rowSums(!is.na(phospho_mat) & !is.finite(phospho_mat)) > 0L)
    message(sprintf(
      "[%s|%s] Sanitized %d non-finite value(s) (-Inf/Inf/NaN) across %d phosphosite(s) to NA",
      ds_id, stratum, n_nonfin_phospho, n_nonfin_rows
    ))
    phospho_mat[!is.finite(phospho_mat)] <- NA_real_
  }

  message(sprintf("[%s|%s] Raw phospho site matrix: %d sites x %d matched samples",
                  ds_id, stratum, nrow(phospho_mat), length(common_samples)))

  # --- 4c. Match phosphosites to host-protein rows --------------------------

  prot_mat_common   <- prot_mat[, common_samples, drop = FALSE]
  site_prot_row_idx <- unname(prot_base_to_row[phospho_gene_base])
  has_prot          <- !is.na(site_prot_row_idx)
  n_matched_prot    <- sum(has_prot)
  n_no_protein      <- sum(!has_prot)

  message(sprintf("[%s|%s] Host-protein matching for per-site linear model: %d / %d sites matched; %d without host protein",
                  ds_id, stratum, n_matched_prot, nrow(phospho_mat), n_no_protein))

  if (n_matched_prot == 0L) {
    message(sprintf("[%s|%s] No phosphosites matched to host protein, skip", ds_id, stratum))
    return(invisible(NULL))
  }

  # Retain sites with matched host protein and >= 1 paired finite observation
  paired_any_fin <- rep(FALSE, nrow(phospho_mat))
  paired_any_fin[has_prot] <- rowSums(
    is.finite(phospho_mat[has_prot, , drop = FALSE]) &
      is.finite(prot_mat_common[site_prot_row_idx[has_prot], , drop = FALSE])
  ) > 0L

  if (!all(paired_any_fin)) {
    n_drop_unpaired      <- sum(!paired_any_fin)
    phospho_mat          <- phospho_mat[paired_any_fin, , drop = FALSE]
    site_prot_row_idx    <- site_prot_row_idx[paired_any_fin]
    phospho_ids_raw      <- phospho_ids_raw[paired_any_fin]
    phospho_gene_ids     <- phospho_gene_ids[paired_any_fin]
    phospho_gene_base    <- phospho_gene_base[paired_any_fin]
    phospho_site_lbl     <- phospho_site_lbl[paired_any_fin]
    phospho_flanking     <- phospho_flanking[paired_any_fin]
    phospho_gene_symbols <- phospho_gene_symbols[paired_any_fin]
    message(sprintf("[%s|%s] Removed %d site(s) without paired finite (phospho, host_protein) values; %d sites remaining",
                    ds_id, stratum, n_drop_unpaired, nrow(phospho_mat)))
  }
  names(site_prot_row_idx) <- phospho_ids_raw

  all_sample_ids <- common_samples

  # Retain full matched-cohort proteomics for fixed per-cohort CSN_SCORE PCA
  prot_mat_full <- prot_mat_common

  # --- 4d. Subset samples by TP53 stratum -----------------------------------

  if (!is.null(sample_subset)) {
    sam_stratum <- intersect(sample_subset, all_sample_ids)
    if (length(sam_stratum) < min_n_pred) {
      message(sprintf("[%s|%s] Only %d samples after TP53 subsetting (need >= %d), skip",
                      ds_id, stratum, length(sam_stratum), min_n_pred))
      return(invisible(NULL))
    }
    phospho_mat     <- phospho_mat[, sam_stratum, drop = FALSE]
    prot_mat_common <- prot_mat_common[, sam_stratum, drop = FALSE]
    all_sample_ids  <- sam_stratum
  }

  message(sprintf("[%s|%s] Working raw log2 phospho matrix (per-site linear model): %d sites x %d samples",
                  ds_id, stratum, nrow(phospho_mat), ncol(phospho_mat)))

  # --- 4e. Identify CSN subunit rows in matched proteomics matrix -----------

  csn_row_map <- list()
  for (sub in subunits) {
    ens_id <- unname(sym2ens[sub])
    if (is.na(ens_id)) {
      message(sprintf("[%s|%s] CSN subunit %s: no Ensembl mapping, skip",
                      ds_id, stratum, sub))
      next
    }
    hit <- which(prot_ensembl_ids_base == ens_id)
    if (length(hit) == 0L) {
      message(sprintf("[%s|%s] CSN subunit %s (%s): not found in proteomics data",
                      ds_id, stratum, sub, ens_id))
      next
    }
    csn_row_map[[sub]] <- hit[1]
  }

  if (length(csn_row_map) == 0L) {
    message(sprintf("[%s|%s] No CSN subunits found in proteomics data, skip",
                    ds_id, stratum))
    return(invisible(NULL))
  }

  present_sub <- names(csn_row_map)
  message(sprintf("[%s|%s] Found %d / %d CSN subunits: %s",
                  ds_id, stratum, length(present_sub), length(subunits),
                  paste(present_sub, collapse = ", ")))

  # Construct CSN_SCORE from full-cohort CSN subunit protein abundances
  mat0_csn_full <- prot_mat_full[unlist(csn_row_map), , drop = FALSE]
  rownames(mat0_csn_full) <- present_sub
  storage.mode(mat0_csn_full) <- "double"

  # --- 4f. Read and impute clinical/histological covariates -----------------

  meta_file <- file.path(ds_dir, paste0(ds_id, "_meta.txt"))
  meta_dt   <- data.table::fread(meta_file, header = TRUE, check.names = FALSE)
  if (nrow(meta_dt) > 0L && meta_dt[[1]][1] == "data_type") {
    meta_dt <- meta_dt[-1, ]
  }
  meta_df <- as.data.frame(meta_dt, check.names = FALSE)
  rownames(meta_df) <- as.character(meta_df[[1]])

  pheno_file <- file.path(ds_dir, paste0(ds_id, "_phenotype.txt"))
  pheno_dt   <- data.table::fread(pheno_file, header = TRUE, check.names = FALSE)
  pheno_df   <- as.data.frame(pheno_dt, check.names = FALSE)
  rownames(pheno_df) <- as.character(pheno_df[[1]])

  cov_df <- data.frame(row.names = all_sample_ids, check.names = FALSE)

  if ("Sex" %in% names(meta_df)) {
    sex_raw <- trimws(tolower(as.character(meta_df[all_sample_ids, "Sex"])))
    sex_num <- rep(NA_real_, length(all_sample_ids))
    sex_num[sex_raw == "female"] <- 0
    sex_num[sex_raw == "male"]   <- 1
    cov_df$sex <- sex_num
  } else {
    message(sprintf("[%s|%s] Warning: 'Sex' column not found in meta.txt", ds_id, stratum))
    cov_df$sex <- NA_real_
  }

  if ("Age" %in% names(meta_df)) {
    cov_df$age <- suppressWarnings(as.numeric(meta_df[all_sample_ids, "Age"]))
  } else {
    message(sprintf("[%s|%s] Warning: 'Age' column not found in meta.txt", ds_id, stratum))
    cov_df$age <- NA_real_
  }

  if ("WES_purity" %in% names(pheno_df)) {
    cov_df$purity <- suppressWarnings(as.numeric(pheno_df[all_sample_ids, "WES_purity"]))
  } else {
    message(sprintf("[%s|%s] Warning: 'WES_purity' column not found in phenotype.txt", ds_id, stratum))
    cov_df$purity <- NA_real_
  }

  imp_result  <- impute_covariates(cov_df)
  cov_imputed <- imp_result$imputed_df
  imp_log     <- imp_result$imputation_log

  message(sprintf("[%s|%s] Covariate imputation:", ds_id, stratum))
  for (cv_name in names(imp_log)) {
    message(sprintf("  %s: %s", cv_name, imp_log[[cv_name]]))
  }

  imp_log_df <- data.frame(
    dataset   = ds_id,
    stratum   = stratum,
    covariate = names(imp_log),
    result    = unlist(imp_log, use.names = FALSE),
    row.names = NULL,
    stringsAsFactors = FALSE
  )
  imp_log_file <- file.path(ds_out, paste0(ds_id, "_", stratum, "_covariate_imputation_log.csv"))
  data.table::fwrite(imp_log_df, imp_log_file)

  # Drop all-NA or constant covariates (e.g., Sex in BRCA, OV, UCEC)
  cov_use   <- cov_imputed
  drop_cols <- character(0)
  for (cn in names(cov_use)) {
    vals <- cov_use[[cn]]
    non_na_vals <- vals[is.finite(vals)]
    if (length(non_na_vals) == 0L || length(unique(non_na_vals)) <= 1L) {
      drop_cols <- c(drop_cols, cn)
    }
  }
  if (length(drop_cols) > 0L) {
    cov_use <- cov_use[, setdiff(names(cov_use), drop_cols), drop = FALSE]
    message(sprintf("[%s|%s] Dropped constant/all-NA covariates: %s",
                    ds_id, stratum, paste(drop_cols, collapse = ", ")))
  }
  message(sprintf("[%s|%s] Covariates retained in model: %s",
                  ds_id, stratum,
                  if (ncol(cov_use) > 0L) paste(names(cov_use), collapse = ", ") else "(none)"))

  # --- 4g. Build predictors: subunits, CSN_SCORE, resid_* -------------------
  csn_res <- build_csn_score(
    mat0                = mat0_csn_full,
    subunits            = present_sub,
    combine_7AB         = TRUE,
    min_members         = MIN_CSN_MEMBERS_FOR_PCA,
    min_samples_pca     = min_n_pred,
    min_samples_subunit = min_n_site,
    min_prop_subunit    = min_prop
  )
  csn_score_vec <- csn_res$score[all_sample_ids]
  names(csn_score_vec) <- all_sample_ids
  csn_score_valid <- sum(is.finite(csn_score_vec))
  csn_diag_df <- cbind(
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
    "[%s|%s] CSN_SCORE (full-cohort protein PCA, SD=1): %d / %d stratum samples | subunits used=%d (%s) | PC1=%.1f%%",
    ds_id, stratum, csn_score_valid, length(csn_score_vec),
    csn_diag_df$n_subunits_used, csn_diag_df$subunits_used,
    csn_diag_df$pc1_var_explained_pct
  ))
  if (nzchar(csn_diag_df$subunits_excluded)) {
    message(sprintf("[%s|%s] Subunits excluded from CSN_SCORE PCA (sparse/constant): %s",
                    ds_id, stratum, csn_diag_df$subunits_excluded))
  }

  predictor_list <- list()
  for (sub in present_sub) {
    v <- as.numeric(prot_mat_common[csn_row_map[[sub]], ])
    names(v) <- all_sample_ids
    predictor_list[[sub]] <- v
  }

  csn_score_available <- (csn_score_valid >= min_n_pred)
  if (csn_score_available) {
    predictor_list[["CSN_SCORE"]] <- csn_score_vec
    for (sub in present_sub) {
      predictor_list[[paste0("resid_", sub)]] <- predictor_list[[sub]]
    }
    message(sprintf("[%s|%s] Added CSN_SCORE and %d resid_* predictors",
                    ds_id, stratum, length(present_sub)))
  } else {
    message(sprintf("[%s|%s] CSN_SCORE has < %d valid samples; skipping CSN_SCORE and resid_*",
                    ds_id, stratum, min_n_pred))
  }

  all_csn_ensembl_base <- unname(sub("\\.[0-9]+$", "", prot_ensembl_ids_raw[unlist(csn_row_map)]))

  # Pre-build annotation lookup indexed by phospho_site_id
  site_annot_dt <- data.frame(
    phospho_site_id   = phospho_ids_raw,
    ensembl_gene_id   = phospho_gene_ids,
    ensembl_gene_base = phospho_gene_base,
    gene_symbol       = phospho_gene_symbols,
    phospho_site      = phospho_site_lbl,
    flanking_15mer    = phospho_flanking,
    stringsAsFactors  = FALSE
  )

  # --- 4h. Run per-site linear regression + squeezeVar per predictor --------

  all_dps_results <- if (export_ds_comb || return_full) list() else NULL
  summary_records <- list()
  vif_records     <- list()

  for (pred_name in names(predictor_list)) {
    message(sprintf("\n  [%s|%s | %s] Running per-site linear model + squeezeVar DPS analysis ...",
                    ds_id, stratum, pred_name))

    is_resid_predictor <- startsWith(pred_name, "resid_")
    base_sub <- if (is_resid_predictor) sub("^resid_", "", pred_name) else pred_name
    pred_vec <- predictor_list[[pred_name]]

    # Complete-case sample selection on predictor and covariates
    ok_pred <- is.finite(pred_vec)
    if (is_resid_predictor) {
      ok_pred <- ok_pred & is.finite(csn_score_vec)
    }
    ok_cov  <- if (ncol(cov_use) > 0L) stats::complete.cases(cov_use) else rep(TRUE, length(all_sample_ids))
    sam_use <- all_sample_ids[ok_pred & ok_cov]

    if (length(sam_use) < min_n_pred) {
      message(sprintf("  [%s|%s | %s] Only %d valid samples (need >= %d), skip",
                      ds_id, stratum, pred_name, length(sam_use), min_n_pred))
      next
    }

    # For TP53_interaction, enforce minimum valid samples per TP53 arm
    if (stratum == "TP53_interaction") {
      sam_mut <- intersect(sam_use, tp53_lists$TP53_MUT)
      sam_wt  <- intersect(sam_use, tp53_lists$TP53_WT)
      if (length(sam_mut) < min_n_arm || length(sam_wt) < min_n_arm) {
        message(sprintf(
          "  [%s|%s | %s] Insufficient per-arm samples (MUT=%d, WT=%d; need >= %d each), skip",
          ds_id, stratum, pred_name, length(sam_mut), length(sam_wt), min_n_arm
        ))
        next
      }
      n_mut_total <- as.integer(length(sam_mut))
      n_wt_total  <- as.integer(length(sam_wt))
      n_eff_total <- 4 * as.numeric(n_mut_total) * as.numeric(n_wt_total) /
        (as.numeric(n_mut_total) + as.numeric(n_wt_total))
      message(sprintf("  [%s|%s | %s] Samples used: %d (MUT=%d, WT=%d, N_eff=%.2f)",
                      ds_id, stratum, pred_name, length(sam_use),
                      n_mut_total, n_wt_total, n_eff_total))
    } else {
      n_mut_total <- NA_integer_
      n_wt_total  <- NA_integer_
      n_eff_total <- as.numeric(length(sam_use))
      message(sprintf("  [%s|%s | %s] Samples used: %d / %d",
                      ds_id, stratum, pred_name, length(sam_use), length(all_sample_ids)))
    }

    # Exclude self-subunit phosphosites prior to modeling
    if (pred_name != "CSN_SCORE") {
      self_ens_base <- sub("\\.[0-9]+$", "", prot_ensembl_ids_raw[csn_row_map[[base_sub]]])
      keep_nonself  <- (phospho_gene_base != self_ens_base)
      n_self_drop   <- sum(!keep_nonself)
      if (n_self_drop > 0L) {
        message(sprintf("  [%s|%s | %s] Excluded %d self-subunit phosphosite(s) prior to per-site linear model",
                        ds_id, stratum, pred_name, n_self_drop))
      }
    } else {
      keep_nonself <- rep(TRUE, nrow(phospho_mat))
    }

    phospho_sub  <- phospho_mat[keep_nonself, sam_use, drop = FALSE]
    prot_sub_all <- prot_mat_common[, sam_use, drop = FALSE]
    prot_idx_sub <- unname(site_prot_row_idx[rownames(phospho_sub)])
    pred_sub     <- pred_vec[sam_use]

    if (!is.finite(stats::sd(pred_sub)) || stats::sd(pred_sub) == 0) {
      message(sprintf("  [%s|%s | %s] Predictor has zero variance on valid samples, skip",
                      ds_id, stratum, pred_name))
      next
    }

    # Paired completeness mask: finite phosphosite AND finite host protein
    valid_mask <- is.finite(phospho_sub) &
      is.finite(prot_sub_all[prot_idx_sub, , drop = FALSE])

    # Filter phosphosites by paired non-missingness
    n_nonmissing <- rowSums(valid_mask)
    threshold    <- max(min_n_site, ceiling(length(sam_use) * min_prop))
    site_keep    <- (n_nonmissing >= threshold)

    if (stratum == "TP53_interaction") {
      mut_cols   <- which(sam_use %in% sam_mut)
      wt_cols    <- which(sam_use %in% sam_wt)
      n_mut_s    <- rowSums(valid_mask[, mut_cols, drop = FALSE])
      n_wt_s     <- rowSums(valid_mask[, wt_cols,  drop = FALSE])
      thresh_mut <- max(min_site_arm, ceiling(length(sam_mut) * min_prop))
      thresh_wt  <- max(min_site_arm, ceiling(length(sam_wt) * min_prop))
      site_keep  <- site_keep & (n_mut_s >= thresh_mut) & (n_wt_s >= thresh_wt)
      message(sprintf(
        "  [%s|%s | %s] Phosphosites retained (paired total >= %d, MUT >= %d, WT >= %d): %d / %d",
        ds_id, stratum, pred_name, threshold, thresh_mut, thresh_wt,
        sum(site_keep), length(site_keep)
      ))
    } else {
      message(sprintf("  [%s|%s | %s] Phosphosites retained (paired >= %d non-NA): %d / %d",
                      ds_id, stratum, pred_name, threshold,
                      sum(site_keep), length(site_keep)))
    }

    phospho_sub  <- phospho_sub[site_keep, , drop = FALSE]
    prot_idx_sub <- prot_idx_sub[site_keep]
    valid_mask   <- valid_mask[site_keep, , drop = FALSE]

    if (nrow(phospho_sub) == 0L) {
      message(sprintf("  [%s|%s | %s] No phosphosites passed paired missingness filter, skip",
                      ds_id, stratum, pred_name))
      next
    }

    # Record per-site paired non-missing sample counts
    kept_site_ids    <- rownames(phospho_sub)
    n_valid_per_site <- setNames(as.integer(rowSums(valid_mask)), kept_site_ids)
    if (stratum == "TP53_interaction") {
      n_mut_per_site <- setNames(as.integer(rowSums(valid_mask[, mut_cols, drop = FALSE])), kept_site_ids)
      n_wt_per_site  <- setNames(as.integer(rowSums(valid_mask[, wt_cols,  drop = FALSE])), kept_site_ids)
      n_eff_per_site <- setNames(
        4 * as.numeric(n_mut_per_site) * as.numeric(n_wt_per_site) /
          (as.numeric(n_mut_per_site) + as.numeric(n_wt_per_site)),
        kept_site_ids
      )
    } else {
      n_mut_per_site <- setNames(rep(NA_integer_, length(kept_site_ids)), kept_site_ids)
      n_wt_per_site  <- setNames(rep(NA_integer_, length(kept_site_ids)), kept_site_ids)
      n_eff_per_site <- setNames(as.numeric(n_valid_per_site), kept_site_ids)
    }

    # Build base design data.frame (host_protein added per site)
    design_df <- data.frame(
      csn_abundance = pred_sub,
      row.names     = sam_use,
      check.names   = FALSE
    )

    if (is_resid_predictor) {
      csn_sub <- csn_score_vec[sam_use]
      design_df$csn_score_cov <- csn_sub
    }

    if (stratum == "TP53_interaction") {
      tp53_stat <- rep(NA_character_, length(sam_use))
      tp53_stat[sam_use %in% tp53_lists$TP53_MUT] <- "MUT"
      tp53_stat[sam_use %in% tp53_lists$TP53_WT]  <- "WT"
      design_df$TP53_status <- factor(tp53_stat, levels = c("WT", "MUT"))
    }

    # Keep only covariates remaining non-constant on sam_use
    active_covs <- character(0)
    if (ncol(cov_use) > 0L) {
      for (cn in names(cov_use)) {
        v_cov <- cov_use[sam_use, cn]
        if (length(unique(v_cov[is.finite(v_cov)])) > 1L) {
          design_df[[cn]] <- v_cov
          active_covs <- c(active_covs, cn)
        }
      }
    }

    # Build model formula (include csn_score_cov * TP53_status for resid_* interactions)
    if (stratum == "TP53_interaction") {
      form_str <- if (is_resid_predictor) {
        "~ csn_abundance * TP53_status + csn_score_cov * TP53_status"
      } else {
        "~ csn_abundance * TP53_status"
      }
    } else {
      form_str <- if (is_resid_predictor) {
        "~ csn_abundance + csn_score_cov"
      } else {
        "~ csn_abundance"
      }
    }
    if (length(active_covs) > 0L) {
      form_str <- paste(form_str, "+", paste(active_covs, collapse = " + "))
    }

    design_mat <- stats::model.matrix(stats::as.formula(form_str), data = design_df)

    # Check base design rank deficiency
    qr_design <- qr(design_mat)
    if (qr_design$rank < ncol(design_mat)) {
      message(sprintf(
        "  [%s|%s | %s] Warning: base design matrix rank-deficient (%d / %d cols); dropping dependent columns",
        ds_id, stratum, pred_name, qr_design$rank, ncol(design_mat)
      ))
      keep_cols  <- sort(qr_design$pivot[seq_len(qr_design$rank)])
      design_mat <- design_mat[, keep_cols, drop = FALSE]
    }

    # Require sufficient residual df after adding host_protein
    if (nrow(design_mat) - (ncol(design_mat) + 1L) < 3L) {
      message(sprintf("  [%s|%s | %s] Residual df < 3 (%d samples, %d params incl. host_protein), skip",
                      ds_id, stratum, pred_name, nrow(design_mat), ncol(design_mat) + 1L))
      next
    }

    # Identify target coefficient
    if (stratum == "TP53_interaction") {
      coef_match <- grep(
        "^csn_abundance:TP53_status|^TP53_status[^:]*:csn_abundance$",
        colnames(design_mat),
        value = TRUE
      )
      coef_name <- if (length(coef_match) > 0L) coef_match[1] else "MISSING_INTERACTION"
    } else {
      coef_name <- "csn_abundance"
    }

    if (!(coef_name %in% colnames(design_mat))) {
      message(sprintf("  [%s|%s | %s] Target coefficient '%s' not estimable, skip",
                      ds_id, stratum, pred_name, coef_name))
      next
    }

    # Log bivariate AND centered multivariable target-coefficient VIF diagnostics
    if (is_resid_predictor) {
      r_sub_csn <- suppressWarnings(stats::cor(pred_sub, csn_sub))
      vif_biv   <- if (is.finite(r_sub_csn) && abs(r_sub_csn) < 1) 1 / (1 - r_sub_csn^2) else Inf
      vif_mv    <- compute_target_vif(design_df, form_str, coef_name, center_continuous = TRUE)
      vif_records[[pred_name]] <- data.frame(
        dataset                    = ds_id,
        stratum                    = stratum,
        predictor                  = pred_name,
        target_coef                = coef_name,
        n_samples                  = length(sam_use),
        cor_with_CSN               = round(r_sub_csn, 4),
        vif_bivariate              = round(vif_biv, 3),
        vif_multivariable_centered = round(vif_mv, 3),
        high_collinearity_gt10     = is.infinite(vif_mv) || (is.finite(vif_mv) && vif_mv > 10),
        stringsAsFactors           = FALSE
      )
    }

    message(sprintf("  [%s|%s | %s] Model Formula: log2(phospho) %s + host_protein",
                    ds_id, stratum, pred_name, form_str))

    # Fit per-site linear regression with squeezeVar
    tt <- fit_persite_lm_squeezevar(
      phospho_sub  = phospho_sub,
      prot_sub_all = prot_sub_all,
      prot_idx_sub = prot_idx_sub,
      valid_mask   = valid_mask,
      design_mat   = design_mat,
      coef_name    = coef_name
    )

    if (is.null(tt) || nrow(tt) == 0L) {
      message(sprintf("  [%s|%s | %s] No estimable phosphosites after per-site linear model + squeezeVar, skip",
                      ds_id, stratum, pred_name))
      next
    }

    n_unest <- nrow(phospho_sub) - nrow(tt)
    if (n_unest > 0L) {
      message(sprintf("  [%s|%s | %s] Dropped %d phosphosite(s) with zero variance or non-estimable coefficient",
                      ds_id, stratum, pred_name, n_unest))
    }

    matched_ids <- tt$phospho_site_id
    annot_idx   <- match(matched_ids, site_annot_dt$phospho_site_id)

    matched_gene_ids   <- site_annot_dt$ensembl_gene_id[annot_idx]
    matched_gene_base  <- site_annot_dt$ensembl_gene_base[annot_idx]
    matched_symbols    <- site_annot_dt$gene_symbol[annot_idx]
    matched_site_lbl   <- site_annot_dt$phospho_site[annot_idx]
    matched_flanking   <- site_annot_dt$flanking_15mer[annot_idx]

    # Flag CSN subunit phosphosites (BH_FDR = NA; excluded from target FDR and PTM-SEA)
    is_pred_flag <- (matched_gene_base %in% all_csn_ensembl_base)

    # Compute BH FDR across non-predictor target phosphosites
    bh_fdr_vec <- rep(NA_real_, nrow(tt))
    target_idx <- which(!is_pred_flag)
    if (length(target_idx) > 0L) {
      bh_fdr_vec[target_idx] <- stats::p.adjust(tt$p_value[target_idx], method = "BH")
    }

    result_df <- data.frame(
      dataset              = ds_id,
      stratum              = stratum,
      csn_subunit          = pred_name,
      phospho_site_id      = matched_ids,
      ensembl_gene_id      = matched_gene_ids,
      ensembl_gene_base    = matched_gene_base,
      gene_symbol          = matched_symbols,
      phospho_site         = matched_site_lbl,
      flanking_15mer       = matched_flanking,
      logFC                = tt$logFC,
      AveExpr              = tt$AveExpr,
      t_statistic          = tt$t_statistic,
      p_value              = tt$p_value,
      BH_FDR               = bh_fdr_vec,
      B_statistic          = tt$B_statistic,
      host_protein_beta    = tt$host_protein_beta,
      host_protein_p_value = tt$host_protein_p_value,
      n_samples            = as.integer(n_valid_per_site[matched_ids]),
      n_samples_MUT        = as.integer(n_mut_per_site[matched_ids]),
      n_samples_WT         = as.integer(n_wt_per_site[matched_ids]),
      n_samples_eff        = as.numeric(n_eff_per_site[matched_ids]),
      n_samples_total      = as.integer(length(sam_use)),
      n_samples_MUT_total  = n_mut_total,
      n_samples_WT_total   = n_wt_total,
      n_samples_eff_total  = n_eff_total,
      df_residual          = tt$df_residual,
      df_prior             = tt$df_prior,
      df_total             = tt$df_total,
      s2_post              = tt$s2_post,
      is_predictor         = is_pred_flag,
      stringsAsFactors     = FALSE,
      check.names          = FALSE
    )

    result_df <- result_df[order(result_df$p_value), ]
    rownames(result_df) <- NULL

    n_tested         <- sum(!result_df$is_predictor)
    n_sig_005        <- sum(!result_df$is_predictor & result_df$BH_FDR < 0.05, na.rm = TRUE)
    n_sig_010        <- sum(!result_df$is_predictor & result_df$BH_FDR < 0.10, na.rm = TRUE)
    n_sig_025        <- sum(!result_df$is_predictor & result_df$BH_FDR < 0.25, na.rm = TRUE)
    n_up_005         <- sum(!result_df$is_predictor & result_df$BH_FDR < 0.05 & result_df$logFC > 0, na.rm = TRUE)
    n_dn_005         <- sum(!result_df$is_predictor & result_df$BH_FDR < 0.05 & result_df$logFC < 0, na.rm = TRUE)
    med_host_beta    <- stats::median(result_df$host_protein_beta[!result_df$is_predictor], na.rm = TRUE)

    message(sprintf(
      "  [%s|%s | %s] Tested (non-predictor): %d | med beta_host=%.3f | BH FDR < 0.05: %d (up=%d, down=%d) | < 0.10: %d | < 0.25: %d",
      ds_id, stratum, pred_name, n_tested, med_host_beta,
      n_sig_005, n_up_005, n_dn_005, n_sig_010, n_sig_025
    ))

    summary_records[[pred_name]] <- data.frame(
      dataset          = ds_id,
      stratum          = stratum,
      csn_subunit      = pred_name,
      n_sites_tested   = as.integer(n_tested),
      median_n_valid   = stats::median(result_df$n_samples[!result_df$is_predictor], na.rm = TRUE),
      n_samples        = as.integer(length(sam_use)),
      n_samples_eff    = round(n_eff_total, 2),
      median_host_beta = round(med_host_beta, 4),
      n_sig_FDR_0.05   = as.integer(n_sig_005),
      n_sig_FDR_0.10   = as.integer(n_sig_010),
      n_sig_FDR_0.25   = as.integer(n_sig_025),
      n_up_FDR_0.05    = as.integer(n_up_005),
      n_down_FDR_0.05  = as.integer(n_dn_005),
      stringsAsFactors = FALSE
    )

    per_sub_file <- file.path(
      ds_out,
      paste0(ds_id, "_", stratum, "_limma_DPS_predictor_", pred_name, ".csv")
    )
    data.table::fwrite(result_df, per_sub_file)

    if (!is.null(all_dps_results)) {
      all_dps_results[[pred_name]] <- result_df
    }
  }

  # --- 4i. Optional per-dataset combined file & compact diagnostics return --

  combined_out <- NULL
  if (!is.null(all_dps_results) && length(all_dps_results) > 0L) {
    combined_out <- data.table::rbindlist(all_dps_results, use.names = TRUE, fill = TRUE)
    if (export_ds_comb) {
      combined_file <- file.path(
        ds_out,
        paste0(ds_id, "_", stratum, "_limma_DPS_all_predictors.csv")
      )
      data.table::fwrite(combined_out, combined_file)
      message(sprintf("\n[%s|%s] Combined CSV saved: %s",
                      ds_id, stratum, basename(combined_file)))
    }
  }

  summary_ds <- if (length(summary_records) > 0L) {
    as.data.frame(data.table::rbindlist(summary_records, use.names = TRUE))
  } else {
    NULL
  }

  vif_df <- if (length(vif_records) > 0L) {
    as.data.frame(data.table::rbindlist(vif_records, use.names = TRUE))
  } else {
    NULL
  }

  invisible(list(
    results  = if (return_full && !is.null(combined_out)) as.data.frame(combined_out) else NULL,
    summary  = summary_ds,
    pca_diag = csn_diag_df,
    vif_diag = vif_df,
    imp_log  = imp_log_df
  ))
}

# ==============================================================================
# Section 5: Run Across All Cohorts and TP53 Strata
# ==============================================================================

all_results   <- list()
all_summaries <- list()
all_pca_diag  <- list()
all_vif_diag  <- list()
all_imp_logs  <- list()

if (RE_RUN_MAIN_ANALYSIS) {
  message("\n============================================================")
  message("  CSN Subunits Phosphoprotein Abundance Per-Site Linear Model + squeezeVar DPS Pipeline")
  message("  Project root : ", BASE_DIR)
  message("  Output root  : ", OUT_ROOT)
  message("  Model        : Per-site linear model: log2(phosphosite) ~ predictor + host_protein + covariates")
  message("  Moderation   : limma::squeezeVar(covariate = raw_phospho_AveExpr, robust = TRUE)")
  message("  Covariates   : Host protein (per-site), Sex, Age, Tumor Purity (WES_purity)")
  message("  Stratification: TP53 somatic mutation status")
  message("  FDR method   : Benjamini-Hochberg (non-predictor sites)")
  message("============================================================\n")

  for (ds in DATASETS) {
    tp53_lists <- get_tp53_sample_lists(ds)

    if (ds %in% DS_SKIP_TP53_STRATIFICATION) {
      strata_to_run <- "TP53_all"
      message(sprintf("[%s] Skipping TP53 stratification (< %d samples in MUT or WT)",
                      ds, MIN_SAMPLES_PER_ARM))
    } else {
      strata_to_run <- TP53_STRATA
    }

    for (st in strata_to_run) {
      if (st == "TP53_all") {
        sample_sub <- NULL
      } else if (st == "TP53_interaction") {
        if (!is.null(tp53_lists) &&
            length(tp53_lists$TP53_MUT) >= MIN_SAMPLES_PER_ARM &&
            length(tp53_lists$TP53_WT)  >= MIN_SAMPLES_PER_ARM) {
          sample_sub <- union(tp53_lists$TP53_MUT, tp53_lists$TP53_WT)
        } else {
          message(sprintf("[%s|%s] Insufficient MUT or WT samples, skip", ds, st))
          next
        }
      } else if (!is.null(tp53_lists)) {
        sample_sub <- tp53_lists[[st]]
        if (is.null(sample_sub) || length(sample_sub) < MIN_SAMPLES_PER_PREDICTOR) {
          message(sprintf("[%s|%s] Fewer than %d samples in stratum, skip",
                          ds, st, MIN_SAMPLES_PER_PREDICTOR))
          next
        }
      } else {
        message(sprintf("[%s|%s] TP53 classification unavailable, skip", ds, st))
        next
      }

      out <- tryCatch(
        run_limma_dps_one_dataset(
          ds_id         = ds,
          stratum       = st,
          sample_subset = sample_sub,
          tp53_lists    = tp53_lists
        ),
        error = function(e) {
          message(sprintf("[%s|%s] ERROR: %s", ds, st, conditionMessage(e)))
          NULL
        }
      )

      if (!is.null(out)) {
        key <- paste(ds, st, sep = "|")
        if (!is.null(out$results))  all_results[[key]]   <- out$results
        if (!is.null(out$summary))  all_summaries[[key]] <- out$summary
        if (!is.null(out$pca_diag)) all_pca_diag[[key]]  <- out$pca_diag
        if (!is.null(out$vif_diag)) all_vif_diag[[key]]  <- out$vif_diag
        if (!is.null(out$imp_log))  all_imp_logs[[key]]  <- out$imp_log
      }
    }
  }
} else {
  message("\n[Skip] RE_RUN_MAIN_ANALYSIS is FALSE. Aggregating existing per-predictor CSVs ...")
  saved_files <- list.files(
    OUT_ROOT,
    pattern    = "_limma_DPS_predictor_.*\\.csv$",
    recursive  = TRUE,
    full.names = TRUE
  )
  saved_files <- saved_files[!grepl("^ALL_datasets_", basename(saved_files))]
  if (length(saved_files) > 0L) {
    message(sprintf("Found %d per-predictor CSV files. Reading ...", length(saved_files)))
    for (sf in saved_files) {
      dt <- data.table::fread(sf)
      dt_np <- dt[is.na(is_predictor) | !as.logical(is_predictor)]
      n_tot <- if ("n_samples_total" %in% names(dt)) as.integer(dt$n_samples_total[1]) else as.integer(max(dt$n_samples, na.rm = TRUE))
      n_eff_tot <- if ("n_samples_eff_total" %in% names(dt)) round(as.numeric(dt$n_samples_eff_total[1]), 2) else as.numeric(n_tot)
      med_hb <- if ("host_protein_beta" %in% names(dt_np)) round(stats::median(dt_np$host_protein_beta, na.rm = TRUE), 4) else NA_real_
      all_summaries[[sf]] <- data.frame(
        dataset          = as.character(dt$dataset[1]),
        stratum          = as.character(dt$stratum[1]),
        csn_subunit      = as.character(dt$csn_subunit[1]),
        n_sites_tested   = as.integer(sum(is.finite(dt_np$p_value))),
        median_n_valid   = stats::median(dt_np$n_samples, na.rm = TRUE),
        n_samples        = n_tot,
        n_samples_eff    = n_eff_tot,
        median_host_beta = med_hb,
        n_sig_FDR_0.05   = as.integer(sum(dt_np$BH_FDR < 0.05, na.rm = TRUE)),
        n_sig_FDR_0.10   = as.integer(sum(dt_np$BH_FDR < 0.10, na.rm = TRUE)),
        n_sig_FDR_0.25   = as.integer(sum(dt_np$BH_FDR < 0.25, na.rm = TRUE)),
        n_up_FDR_0.05    = as.integer(sum(dt_np$BH_FDR < 0.05 & dt_np$logFC > 0, na.rm = TRUE)),
        n_down_FDR_0.05  = as.integer(sum(dt_np$BH_FDR < 0.05 & dt_np$logFC < 0, na.rm = TRUE)),
        stringsAsFactors = FALSE
      )
      if (EXPORT_PER_STRATUM_COMBINED || EXPORT_GRAND_COMBINED) {
        all_results[[sf]] <- dt
      }
    }
  } else {
    warning("No previously saved per-predictor CSV files found in OUT_ROOT.")
  }
}

# ==============================================================================
# Section 6: Grand Combined Tables (Optional), Summaries, and Diagnostics
# ==============================================================================

if (length(all_results) > 0L && (EXPORT_PER_STRATUM_COMBINED || EXPORT_GRAND_COMBINED)) {
  grand_combined <- data.table::rbindlist(all_results, use.names = TRUE, fill = TRUE)

  if (EXPORT_PER_STRATUM_COMBINED) {
    for (st in TP53_STRATA) {
      st_data <- grand_combined[stratum == st]
      if (nrow(st_data) == 0L) next
      st_dir <- file.path(OUT_ROOT, st)
      dir.create(st_dir, showWarnings = FALSE, recursive = TRUE)
      combined_csv <- file.path(st_dir, paste0("ALL_datasets_", st, "_limma_DPS_all_predictors.csv"))
      data.table::fwrite(st_data, combined_csv)
      message(sprintf("[%s] Combined CSV saved: %s", st, basename(combined_csv)))
    }
  }

  if (EXPORT_GRAND_COMBINED) {
    grand_file <- file.path(OUT_ROOT, "ALL_datasets_ALL_strata_limma_DPS_all_predictors.csv")
    data.table::fwrite(grand_combined, grand_file)
    message(sprintf("Grand combined CSV saved: %s", grand_file))
  }
}

if (length(all_summaries) > 0L) {
  summary_df <- as.data.frame(data.table::rbindlist(all_summaries, use.names = TRUE, fill = TRUE))
  summary_df <- summary_df[order(summary_df$stratum, summary_df$dataset, summary_df$csn_subunit), ]
  rownames(summary_df) <- NULL

  summary_file <- file.path(OUT_ROOT, "ALL_datasets_ALL_strata_limma_DPS_summary.csv")
  data.table::fwrite(summary_df, summary_file)
  message(sprintf("\nSummary CSV saved: %s", summary_file))

  for (st in TP53_STRATA) {
    st_summary <- summary_df[summary_df$stratum == st, , drop = FALSE]
    if (nrow(st_summary) == 0L) next
    st_dir <- file.path(OUT_ROOT, st)
    dir.create(st_dir, showWarnings = FALSE, recursive = TRUE)
    data.table::fwrite(
      st_summary,
      file.path(st_dir, paste0("ALL_datasets_", st, "_limma_DPS_summary.csv"))
    )
  }

  message("\n========== DPS Analysis Summary (excluding predictor constructs) ==========")
  print(summary_df, row.names = FALSE)
}

# Save combined covariate imputation log
if (length(all_imp_logs) > 0L) {
  combined_imp <- data.table::rbindlist(all_imp_logs, use.names = TRUE, fill = TRUE)
  imp_combined_file <- file.path(OUT_ROOT, "ALL_datasets_ALL_strata_covariate_imputation_log.csv")
  data.table::fwrite(combined_imp, imp_combined_file)
  message(sprintf("Combined imputation log saved: %s", imp_combined_file))
}

# Save CSN_SCORE PCA diagnostics
if (length(all_pca_diag) > 0L) {
  pca_diag_all <- data.table::rbindlist(all_pca_diag, use.names = TRUE, fill = TRUE)
  pca_diag_file <- file.path(OUT_ROOT, "CSN_SCORE_PCA_diagnostics.csv")
  data.table::fwrite(pca_diag_all, pca_diag_file)
  message(sprintf("CSN_SCORE PCA diagnostics saved: %s", pca_diag_file))
}

# Save resid_* collinearity / VIF diagnostics
if (length(all_vif_diag) > 0L) {
  vif_diag_all <- data.table::rbindlist(all_vif_diag, use.names = TRUE, fill = TRUE)
  vif_diag_file <- file.path(OUT_ROOT, "resid_collinearity_VIF_diagnostics.csv")
  data.table::fwrite(vif_diag_all, vif_diag_file)
  message(sprintf("Collinearity VIF diagnostics saved: %s", vif_diag_file))
}

# ==============================================================================
# Section 7: Reproducibility Record
# ==============================================================================

session_file <- file.path(OUT_ROOT, "sessionInfo.txt")
writeLines(
  c(
    paste("Run date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste("Project root:", BASE_DIR),
    paste("Output directory:", OUT_ROOT),
    sprintf(
      "Parameters: Per-site linear model (host_protein covariate) + limma::squeezeVar(covariate=raw_phospho_AveExpr, robust=TRUE) | MIN_SAMPLES_PER_PREDICTOR=%d | MIN_SAMPLES_PER_ARM=%d | MIN_SAMPLES_PER_SITE=%d | MIN_NONMISSING_PROP=%.2f | MIN_SITE_SAMPLES_PER_ARM=%d",
      MIN_SAMPLES_PER_PREDICTOR, MIN_SAMPLES_PER_ARM, MIN_SAMPLES_PER_SITE,
      MIN_NONMISSING_PROP, MIN_SITE_SAMPLES_PER_ARM
    ),
    "",
    utils::capture.output(utils::sessionInfo())
  ),
  session_file
)
message(sprintf("Reproducibility log saved: %s", session_file))

message("\n============================================================")
message("  All limma DPS analyses completed!")
message(sprintf("  Output directory: %s", OUT_ROOT))
message("============================================================\n")
