################################################################################
# CSN Subunits Protein Pairwise Correlation Heatmaps (CPTAC)
#
# Input : CPTAC tumor proteomics, clinical metadata, and TP53 status across 10 cohorts.
# Method: Compute unadjusted and covariate-adjusted partial Pearson correlations across the 10 CSN subunits with BH FDR.
# Output: Per-cohort correlation heatmaps (TIFF/PDF), Fisher-z TP53 comparisons, and summary CSV/XLSX tables.
################################################################################

# ==============================================================================
# Section 0: Package Verification and Loading
# ==============================================================================

required_cran <- c(
  "data.table", "dplyr", "tidyr", "readr", "stringr",
  "ggplot2", "scales", "openxlsx"
)
required_bioc <- c("AnnotationDbi", "org.Hs.eg.db")

missing_cran <- required_cran[!vapply(required_cran, requireNamespace, logical(1), quietly = TRUE)]
missing_bioc <- required_bioc[!vapply(required_bioc, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_cran) > 0 || length(missing_bioc) > 0) {
  msg <- "Missing required R package(s).\n"
  if (length(missing_cran) > 0) {
    msg <- paste0(
      msg, "  Install CRAN packages: install.packages(c(",
      paste(sprintf('"%s"', missing_cran), collapse = ", "), "))\n"
    )
  }
  if (length(missing_bioc) > 0) {
    msg <- paste0(
      msg, "  Install Bioconductor packages: BiocManager::install(c(",
      paste(sprintf('"%s"', missing_bioc), collapse = ", "), "))\n"
    )
  }
  stop(msg, call. = FALSE)
}

# Load Bioconductor annotation packages before dplyr/tidyr to avoid verb masking
suppressPackageStartupMessages({
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(ggplot2)
  library(scales)
  library(openxlsx)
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
  if (length(file_arg) > 0) {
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
    "or setwd() to the project root before running this script."
  )
}

BASE_DIR <- resolve_base_path()
OUT_ROOT <- file.path(BASE_DIR, "CSN_subunits_protein_abundance_pairwise_correlation")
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
TP53_STRATA <- c("TP53_all", "TP53_MUT", "TP53_WT")

# Cohorts excluded from TP53 stratification (< 10 MUT or WT samples)
DS_SKIP_TP53_STRATIFICATION <- c("CCRCC", "LSCC", "OV")

# Heatmap diverging palette (Coolwarm blue-white-red)
CELL_BLUE  <- "#3B4CC0"
CELL_WHITE <- "#F7F7F7"
CELL_RED   <- "#B40426"

MIN_PAIRS <- 10L  # min pairwise samples

# Validate required input files upfront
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
if (length(missing_inputs) > 0) {
  stop("Missing required CPTAC input file(s):\n  ",
       paste(missing_inputs, collapse = "\n  "))
}

missing_tp53 <- tp53_paths[!file.exists(tp53_paths)]
if (length(missing_tp53) > 0) {
  stop(
    "Missing TP53 classification file(s):\n  ",
    paste(missing_tp53, collapse = "\n  "),
    "\nPlease run classify_TP53_mutation_for_linkedomicskb.R first."
  )
}

message("============================================================")
message("  CSN Subunits Protein Abundance Pairwise Correlation")
message("  Project root:     ", BASE_DIR)
message("  Output directory: ", OUT_ROOT)
message("============================================================")

# ==============================================================================
# Section 2: Deterministic Ensembl-to-Gene-Symbol Mapping
# ==============================================================================

message("[Mapping] Building Ensembl gene ID to symbol mapping ...")

orgdb_map <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys    = CSN_SUBUNITS,
  columns = c("SYMBOL", "ENSEMBL"),
  keytype = "SYMBOL"
)
orgdb_map <- orgdb_map[!is.na(orgdb_map$ENSEMBL) & !is.na(orgdb_map$SYMBOL), , drop = FALSE]

canonical_df <- data.frame(
  SYMBOL  = names(CANONICAL_CSN_ENSEMBL),
  ENSEMBL = unname(CANONICAL_CSN_ENSEMBL),
  stringsAsFactors = FALSE
)

# Prefer canonical GRCh38 IDs before alternative org.Hs.eg.db IDs
csn_ensembl_map <- unique(rbind(canonical_df, orgdb_map[, c("SYMBOL", "ENSEMBL")]))
csn_ensembl_map <- csn_ensembl_map[!duplicated(csn_ensembl_map$ENSEMBL), , drop = FALSE]

ensembl_to_symbol <- setNames(csn_ensembl_map$SYMBOL, csn_ensembl_map$ENSEMBL)
symbol_to_ensembl <- CANONICAL_CSN_ENSEMBL

message(sprintf(
  "[Mapping] Covered %d / %d CSN subunits across %d Ensembl ID entries",
  length(unique(csn_ensembl_map$SYMBOL)),
  length(CSN_SUBUNITS),
  nrow(csn_ensembl_map)
))

# ==============================================================================
# Section 3: Helper Functions (Formatting, Covariates, Partial Correlation)
# ==============================================================================

.safe_fs <- function(x) gsub("[^A-Za-z0-9._-]+", "_", as.character(x))

clean_char_field <- function(x) {
  x <- trimws(as.character(x))
  x[is.na(x) | x %in% c("", ".", "NA", "NaN", "nan", "Not Reported", "Unknown")] <- NA_character_
  x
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
    df_sheet <- sheets_list[[sheet_name]]
    if (is.null(df_sheet) || nrow(df_sheet) == 0L) next
    # Excel worksheet names are limited to 31 characters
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

#' Impute missing covariates per cohort/stratum
impute_covariates <- function(cov_df, ds_id, stratum = "TP53_all") {
  n_total   <- nrow(cov_df)
  log_rows  <- list()

  # 1. Sex: binary categorical (Female = 0, Male = 1) -> mode imputation
  if ("sex" %in% names(cov_df)) {
    n_miss <- sum(is.na(cov_df$sex))
    if (n_miss > 0L && n_miss < n_total) {
      tab_sex  <- sort(table(cov_df$sex[!is.na(cov_df$sex)]), decreasing = TRUE)
      mode_val <- as.numeric(names(tab_sex)[1L])
      mode_lbl <- ifelse(mode_val == 0, "Female (0)", "Male (1)")
      cov_df$sex[is.na(cov_df$sex)] <- mode_val
      res_msg <- sprintf("Imputed %d / %d missing Sex values with mode = %s",
                         n_miss, n_total, mode_lbl)
      imp_val <- mode_val
      imp_mth <- "mode"
    } else if (n_miss == n_total) {
      res_msg <- "All Sex values missing; column dropped"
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

  # 2. Age: continuous -> median imputation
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
      res_msg <- "All Age values missing; column dropped"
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

  # 3. Tumor purity (WES_purity): continuous -> median imputation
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
      res_msg <- "All WES_purity values missing; column dropped"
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

#' Compute exact bivariate or FWL partial Pearson correlation for one gene pair
compute_pair_correlation <- function(x, y, ds_id, stratum, gx, gy,
                                     version = c("NoCovariate", "CovariateAdj"),
                                     covars = NULL, min_pairs = MIN_PAIRS) {
  version <- match.arg(version)
  stopifnot(!is.null(names(x)), identical(names(x), names(y)))
  sam <- names(x)

  ok_xy <- is.finite(x) & is.finite(y)
  if (sum(ok_xy) < min_pairs) return(NULL)

  if (version == "NoCovariate" || is.null(covars)) {
    xv <- as.numeric(x[ok_xy])
    yv <- as.numeric(y[ok_xy])
    n  <- length(xv)
    if (stats::sd(xv) == 0 || stats::sd(yv) == 0) return(NULL)

    k  <- 0L
    df <- n - 2L
    if (df < 1L) return(NULL)

    r   <- max(-1, min(1, stats::cor(xv, yv, method = "pearson")))
    fit <- stats::lm(yv ~ xv)
    slope_val    <- unname(stats::coef(fit)[["xv"]])
    inter_val    <- unname(stats::coef(fit)[["(Intercept)"]])
    r2_val       <- summary(fit)$r.squared
    cov_used_str <- "none"
  } else {
    C <- as.data.frame(covars, check.names = FALSE)
    if (is.null(rownames(C))) {
      stop("[compute_pair_correlation] covars must have rownames = sample IDs")
    }
    idx_c <- match(sam[ok_xy], rownames(C))
    C_sub <- C[idx_c, , drop = FALSE]
    rownames(C_sub) <- sam[ok_xy]

    # Drop covariates that are entirely NA on this pairwise sample set
    if (ncol(C_sub) > 0L) {
      all_na <- vapply(C_sub, function(v) all(is.na(v)), logical(1))
      if (any(all_na)) C_sub <- C_sub[, !all_na, drop = FALSE]
    }

    ok_cov <- if (ncol(C_sub) == 0L) {
      rep(TRUE, nrow(C_sub))
    } else {
      stats::complete.cases(C_sub)
    }
    if (sum(ok_cov) < min_pairs) return(NULL)

    xv    <- as.numeric(x[ok_xy][ok_cov])
    yv    <- as.numeric(y[ok_xy][ok_cov])
    C_use <- C_sub[ok_cov, , drop = FALSE]
    n     <- length(xv)

    # Drop zero-variance / single-level covariates on this exact sample subset
    if (ncol(C_use) > 0L) {
      is_const <- vapply(C_use, function(v) {
        if (is.factor(v) || is.character(v)) {
          length(unique(v)) <= 1L
        } else {
          vn <- as.numeric(v)
          !is.finite(stats::var(vn)) || stats::var(vn) == 0
        }
      }, logical(1))
      if (any(is_const)) C_use <- C_use[, !is_const, drop = FALSE]
    }

    des <- if (ncol(C_use) == 0L) {
      matrix(1, nrow = n, ncol = 1L, dimnames = list(NULL, "(Intercept)"))
    } else {
      stats::model.matrix(~ 1 + ., data = C_use)
    }

    fit_x <- stats::lm.fit(x = des, y = xv)
    fit_y <- stats::lm.fit(x = des, y = yv)

    k  <- as.integer(fit_x$rank - 1L)
    df <- as.integer(n - 2L - k)
    if (df < 1L) return(NULL)

    xr <- fit_x$residuals
    yr <- fit_y$residuals
    if (stats::sd(xr) == 0 || stats::sd(yr) == 0) return(NULL)

    cov_disp_map <- c(sex = "Sex", age = "Age", purity = "Purity")
    cov_used_str <- if (ncol(C_use) > 0L) {
      paste(
        ifelse(names(C_use) %in% names(cov_disp_map),
               unname(cov_disp_map[names(C_use)]), names(C_use)),
        collapse = ", "
      )
    } else {
      "none"
    }

    r   <- max(-1, min(1, stats::cor(xr, yr, method = "pearson")))
    fit <- stats::lm(yr ~ xr)
    slope_val <- unname(stats::coef(fit)[["xr"]])
    # Residualized intercept is undefined (NA); R2 is partial r^2
    inter_val <- NA_real_
    r2_val    <- summary(fit)$r.squared
  }

  if (abs(r) >= 1) {
    t_stat <- sign(r) * Inf
    p_val  <- 0
  } else {
    t_stat <- r * sqrt(df / (1 - r^2))
    p_val  <- 2 * stats::pt(-abs(t_stat), df = df)
  }

  # 95% CI via Fisher's z
  if (df > 1L && abs(r) < 1) {
    z_val   <- atanh(r)
    se_z    <- 1 / sqrt(df - 1L)
    z_crit  <- stats::qnorm(0.975)
    ci_low  <- tanh(z_val - z_crit * se_z)
    ci_high <- tanh(z_val + z_crit * se_z)
  } else {
    ci_low  <- NA_real_
    ci_high <- NA_real_
  }

  data.frame(
    dataset          = ds_id,
    stratum          = stratum,
    version          = version,
    gene_x           = gx,
    gene_y           = gy,
    n                = as.integer(n),
    n_covariates_adj = as.integer(k),
    covariates_used  = cov_used_str,
    df               = as.integer(df),
    pearson_r        = r,
    ci95_low         = ci_low,
    ci95_high        = ci_high,
    pearson_t        = t_stat,
    pearson_p        = p_val,
    R2               = r2_val,
    slope            = slope_val,
    intercept        = inter_val,
    stringsAsFactors = FALSE,
    check.names      = FALSE
  )
}

#' Read TP53 binary classification sample lists for a given CPTAC cohort
get_tp53_sample_lists <- function(ds_id, tp53_dir = TP53_DIR) {
  tp53_file <- file.path(tp53_dir, paste0(ds_id, "_TP53_classification.csv"))
  if (!file.exists(tp53_file)) {
    message(sprintf("[TP53] %s: classification file not found: %s",
                    ds_id, basename(tp53_file)))
    return(NULL)
  }

  tp53_df <- data.table::fread(tp53_file, header = TRUE, check.names = FALSE)
  req_cols <- c("sample_id", "wt", "mt")
  if (!all(req_cols %in% names(tp53_df))) {
    stop(sprintf("[TP53] %s classification file missing required columns: %s",
                 ds_id, paste(setdiff(req_cols, names(tp53_df)), collapse = ", ")))
  }

  all_ids <- as.character(tp53_df$sample_id)
  mut_ids <- as.character(tp53_df$sample_id[tp53_df$mt == 1])
  wt_ids  <- as.character(tp53_df$sample_id[tp53_df$wt == 1])

  message(sprintf("[TP53] %s (WES MAF): Total=%d, TP53_MUT=%d, TP53_WT=%d",
                  ds_id, length(all_ids), length(mut_ids), length(wt_ids)))

  list(
    TP53_all = all_ids,
    TP53_MUT = mut_ids,
    TP53_WT  = wt_ids
  )
}

# ==============================================================================
# Section 4: Per-Cohort & Per-Stratum Pairwise Correlation Pipeline
# ==============================================================================

csn_pairwise_correlation_one_ds <- function(
    ds_id,
    stratum       = "TP53_all",
    sample_subset = NULL,
    base_dir      = BASE_DIR,
    out_root      = OUT_ROOT,
    subunits      = CSN_SUBUNITS,
    min_pairs     = MIN_PAIRS,
    ensembl2sym   = ensembl_to_symbol,
    canonical_ens = symbol_to_ensembl
) {
  ds_dir <- file.path(base_dir, ds_id)
  ds_out <- file.path(out_root, stratum, ds_id)
  dir.create(ds_out, recursive = TRUE, showWarnings = FALSE)

  message(sprintf("\n========== Processing dataset: %s | Stratum: %s ==========",
                  ds_id, stratum))

  # --- 4a. Read proteomics matrix and map Ensembl IDs -----------------------
  prot_file <- file.path(
    ds_dir,
    paste0(ds_id, "_proteomics_gene_abundance_log2_reference_intensity_normalized_Tumor.txt")
  )
  if (!file.exists(prot_file)) {
    message(sprintf("[%s|%s] Proteomics file not found: %s",
                    ds_id, stratum, basename(prot_file)))
    return(invisible(NULL))
  }

  prot_dt <- data.table::fread(
    prot_file,
    header      = TRUE,
    check.names = FALSE,
    na.strings  = c("NA", "NaN", "nan", "")
  )
  idx_col <- names(prot_dt)[1L]
  ensembl_ids_raw  <- as.character(prot_dt[[idx_col]])
  ensembl_ids_base <- sub("\\..*$", "", ensembl_ids_raw)

  hit_idx <- which(ensembl_ids_base %in% names(ensembl2sym))
  if (length(hit_idx) == 0L) {
    message(sprintf("[%s|%s] No CSN subunit Ensembl IDs found in proteomics data",
                    ds_id, stratum))
    return(invisible(NULL))
  }

  all_sample_ids <- setdiff(names(prot_dt), idx_col)
  mat_raw <- as.matrix(prot_dt[hit_idx, all_sample_ids, with = FALSE])
  storage.mode(mat_raw) <- "double"
  hit_bases <- ensembl_ids_base[hit_idx]
  hit_syms  <- unname(ensembl2sym[hit_bases])

  # Deduplicate multi-mapped Ensembl rows (prefer canonical GRCh38 ID)
  unique_syms <- intersect(subunits, unique(hit_syms))
  if (length(unique_syms) < 2L) {
    message(sprintf("[%s|%s] Fewer than 2 CSN subunits quantified, skipping",
                    ds_id, stratum))
    return(invisible(NULL))
  }

  keep_rows <- integer(length(unique_syms))
  for (i in seq_along(unique_syms)) {
    sym <- unique_syms[i]
    rows_sym <- which(hit_syms == sym)
    if (length(rows_sym) == 1L) {
      keep_rows[i] <- rows_sym
    } else {
      canon_match <- rows_sym[hit_bases[rows_sym] == canonical_ens[[sym]]]
      if (length(canon_match) >= 1L) {
        keep_rows[i] <- canon_match[1L]
      } else {
        non_na_cnt <- rowSums(is.finite(mat_raw[rows_sym, , drop = FALSE]))
        keep_rows[i] <- rows_sym[which.max(non_na_cnt)]
      }
      message(sprintf("[%s|%s] Multiple Ensembl rows matched %s (%s); selected %s",
                      ds_id, stratum, sym,
                      paste(hit_bases[rows_sym], collapse = ", "),
                      hit_bases[keep_rows[i]]))
    }
  }

  mat0 <- mat_raw[keep_rows, , drop = FALSE]
  rownames(mat0) <- unique_syms
  stopifnot(!anyDuplicated(rownames(mat0)))

  # --- 4b. Subset samples by TP53 stratum -----------------------------------
  if (!is.null(sample_subset)) {
    sam_use <- intersect(colnames(mat0), sample_subset)
    if (length(sam_use) < min_pairs) {
      message(sprintf("[%s|%s] Only %d samples after subsetting (need >= %d), skipping",
                      ds_id, stratum, length(sam_use), min_pairs))
      return(invisible(NULL))
    }
    mat0 <- mat0[, sam_use, drop = FALSE]
  }

  sam_all <- colnames(mat0)
  present <- rownames(mat0)
  non_na_per_gene <- rowSums(is.finite(mat0))
  message(sprintf(
    "[%s|%s] Matched %d / %d CSN subunits across %d tumor samples (%s)",
    ds_id, stratum, length(present), length(subunits), length(sam_all),
    paste(sprintf("%s:%d", present, non_na_per_gene), collapse = ", ")
  ))

  # --- 4c. Read and align clinical/histological covariates ------------------
  meta_file <- file.path(ds_dir, paste0(ds_id, "_meta.txt"))
  meta_dt   <- data.table::fread(meta_file, header = TRUE, check.names = FALSE)
  if (nrow(meta_dt) > 0L && meta_dt[[1L]][1L] == "data_type") {
    meta_dt <- meta_dt[-1L, ]
  }
  meta_id_col <- names(meta_dt)[1L]
  meta_df <- as.data.frame(meta_dt, check.names = FALSE, stringsAsFactors = FALSE)
  rownames(meta_df) <- as.character(meta_df[[meta_id_col]])

  pheno_file <- file.path(ds_dir, paste0(ds_id, "_phenotype.txt"))
  pheno_dt   <- data.table::fread(pheno_file, header = TRUE, check.names = FALSE)
  pheno_id_col <- names(pheno_dt)[1L]
  pheno_df <- as.data.frame(pheno_dt, check.names = FALSE, stringsAsFactors = FALSE)
  rownames(pheno_df) <- as.character(pheno_df[[pheno_id_col]])

  cov_df <- data.frame(row.names = sam_all, check.names = FALSE)

  meta_idx  <- match(sam_all, rownames(meta_df))
  pheno_idx <- match(sam_all, rownames(pheno_df))

  if ("Sex" %in% names(meta_df)) {
    sex_raw <- tolower(clean_char_field(meta_df[meta_idx, "Sex"]))
    sex_num <- rep(NA_real_, length(sam_all))
    sex_num[sex_raw == "female"] <- 0
    sex_num[sex_raw == "male"]   <- 1
    cov_df$sex <- sex_num
  } else {
    message(sprintf("[%s|%s] Warning: 'Sex' column not found in meta.txt", ds_id, stratum))
    cov_df$sex <- NA_real_
  }

  if ("Age" %in% names(meta_df)) {
    age_raw <- clean_char_field(meta_df[meta_idx, "Age"])
    cov_df$age <- suppressWarnings(as.numeric(age_raw))
  } else {
    message(sprintf("[%s|%s] Warning: 'Age' column not found in meta.txt", ds_id, stratum))
    cov_df$age <- NA_real_
  }

  if ("WES_purity" %in% names(pheno_df)) {
    pur_raw <- clean_char_field(pheno_df[pheno_idx, "WES_purity"])
    cov_df$purity <- suppressWarnings(as.numeric(pur_raw))
  } else {
    message(sprintf("[%s|%s] Warning: 'WES_purity' column not found in phenotype.txt",
                    ds_id, stratum))
    cov_df$purity <- NA_real_
  }

  imp_result  <- impute_covariates(cov_df, ds_id, stratum)
  cov_imputed <- imp_result$imputed_df
  imp_table   <- imp_result$imputation_table

  message(sprintf("[%s|%s] Covariate imputation summary:", ds_id, stratum))
  for (ri in seq_len(nrow(imp_table))) {
    message(sprintf("  %s: %s", imp_table$covariate[ri], imp_table$result[ri]))
  }

  # --- 4d. Evaluate all unique subunit pairs --------------------------------
  pairs    <- utils::combn(present, 2L, simplify = FALSE)
  all_rows <- list()

  for (p in pairs) {
    gx <- p[1L]
    gy <- p[2L]
    x  <- stats::setNames(as.numeric(mat0[gx, sam_all]), sam_all)
    y  <- stats::setNames(as.numeric(mat0[gy, sam_all]), sam_all)

    row_raw <- compute_pair_correlation(
      x = x, y = y, ds_id = ds_id, stratum = stratum, gx = gx, gy = gy,
      version = "NoCovariate", covars = NULL, min_pairs = min_pairs
    )
    if (!is.null(row_raw)) {
      all_rows[[length(all_rows) + 1L]] <- row_raw
    }

    row_adj <- compute_pair_correlation(
      x = x, y = y, ds_id = ds_id, stratum = stratum, gx = gx, gy = gy,
      version = "CovariateAdj", covars = cov_imputed, min_pairs = min_pairs
    )
    if (!is.null(row_adj)) {
      all_rows[[length(all_rows) + 1L]] <- row_adj
    }
  }

  if (length(all_rows) == 0L) {
    message(sprintf("[%s|%s] No evaluable subunit pairs with n >= %d",
                    ds_id, stratum, min_pairs))
    return(invisible(NULL))
  }

  RES <- do.call(rbind, all_rows)
  rownames(RES) <- NULL

  # Benjamini-Hochberg FDR adjustment per version within this (dataset, stratum)
  RES$pearson_padj <- stats::ave(
    RES$pearson_p,
    interaction(RES$dataset, RES$stratum, RES$version, drop = TRUE),
    FUN = function(pv) stats::p.adjust(pv, method = "BH")
  )

  # Order columns cleanly for downstream compatibility
  col_order <- c(
    "dataset", "stratum", "version", "gene_x", "gene_y",
    "n", "n_covariates_adj", "covariates_used", "df",
    "pearson_r", "ci95_low", "ci95_high", "pearson_t",
    "pearson_p", "pearson_padj",
    "R2", "slope", "intercept"
  )
  RES <- RES[, col_order, drop = FALSE]

  # --- 4e. Save per-cohort CSV, styled XLSX, and imputation log -------------
  out_csv <- file.path(ds_out, paste0(ds_id, "_", stratum, "_pairwise_correlations.csv"))
  data.table::fwrite(RES, out_csv)
  message(sprintf("[%s|%s] CSV saved: %s", ds_id, stratum, out_csv))

  out_xlsx <- file.path(ds_out, paste0(ds_id, "_", stratum, "_pairwise_correlations.xlsx"))
  sheets_ds <- lapply(
    stats::setNames(unique(RES$version), unique(RES$version)),
    function(ver) RES[RES$version == ver, , drop = FALSE]
  )
  write_styled_xlsx(sheets_ds, out_xlsx)
  message(sprintf("[%s|%s] XLSX saved: %s", ds_id, stratum, out_xlsx))

  imp_log_file <- file.path(
    ds_out,
    paste0(ds_id, "_", stratum, "_covariate_imputation_log.csv")
  )
  data.table::fwrite(imp_table, imp_log_file)
  message(sprintf("[%s|%s] Imputation log saved: %s", ds_id, stratum, imp_log_file))

  invisible(RES)
}

# ==============================================================================
# Section 5: Between-Stratum Fisher's r-to-z Comparison (TP53_MUT vs TP53_WT)
# ==============================================================================

compare_tp53_strata_fisher_z <- function(combined_df) {
  mut_df <- combined_df[combined_df$stratum == "TP53_MUT", , drop = FALSE]
  wt_df  <- combined_df[combined_df$stratum == "TP53_WT",  , drop = FALSE]
  if (nrow(mut_df) == 0L || nrow(wt_df) == 0L) return(NULL)

  key_cols <- c("dataset", "version", "gene_x", "gene_y")
  keep_mut <- c(key_cols, "n", "n_covariates_adj", "df", "pearson_r", "pearson_p", "pearson_padj")
  keep_wt  <- keep_mut

  m_sub <- mut_df[, keep_mut, drop = FALSE]
  w_sub <- wt_df[, keep_wt, drop = FALSE]

  names(m_sub)[!(names(m_sub) %in% key_cols)] <- paste0(
    names(m_sub)[!(names(m_sub) %in% key_cols)], "_MUT"
  )
  names(w_sub)[!(names(w_sub) %in% key_cols)] <- paste0(
    names(w_sub)[!(names(w_sub) %in% key_cols)], "_WT"
  )

  cmp <- merge(m_sub, w_sub, by = key_cols, sort = FALSE)
  if (nrow(cmp) == 0L) return(NULL)

  # Order rows deterministically by dataset, version, and CSN_SUBUNITS pair order
  cmp <- cmp[order(
    match(cmp$dataset, DATASETS),
    match(cmp$version, c("NoCovariate", "CovariateAdj")),
    match(cmp$gene_x, CSN_SUBUNITS),
    match(cmp$gene_y, CSN_SUBUNITS)
  ), , drop = FALSE]

  # Partial correlation Fisher's z variance = 1 / (n - 3 - k) = 1 / (df - 1)
  valid <- cmp$df_MUT > 1L & cmp$df_WT > 1L &
    abs(cmp$pearson_r_MUT) < 1 & abs(cmp$pearson_r_WT) < 1

  cmp$delta_r_MUT_minus_WT <- cmp$pearson_r_MUT - cmp$pearson_r_WT
  cmp$fisher_z_diff        <- NA_real_
  cmp$fisher_p_diff        <- NA_real_

  if (any(valid)) {
    z_mut  <- atanh(cmp$pearson_r_MUT[valid])
    z_wt   <- atanh(cmp$pearson_r_WT[valid])
    se_dz  <- sqrt(1 / (cmp$df_MUT[valid] - 1L) + 1 / (cmp$df_WT[valid] - 1L))
    z_diff <- (z_mut - z_wt) / se_dz
    cmp$fisher_z_diff[valid] <- z_diff
    cmp$fisher_p_diff[valid] <- 2 * stats::pnorm(-abs(z_diff))
  }

  cmp$fisher_padj_diff <- stats::ave(
    cmp$fisher_p_diff,
    interaction(cmp$dataset, cmp$version, drop = TRUE),
    FUN = function(pv) stats::p.adjust(pv, method = "BH")
  )

  rownames(cmp) <- NULL
  cmp
}

# ==============================================================================
# Section 6: Correlation Heatmap Functions
# ==============================================================================

#' Build uniform 10x10 symmetric correlation grid
.build_corr_grid <- function(csv_path, version, sub_order = CSN_SUBUNITS) {
  stopifnot(file.exists(csv_path))
  df <- suppressMessages(readr::read_csv(csv_path, show_col_types = FALSE))
  req <- c("version", "gene_x", "gene_y", "n", "pearson_r", "pearson_padj")
  if (!all(req %in% names(df))) {
    stop("CSV missing required columns: ",
         paste(setdiff(req, names(df)), collapse = ", "))
  }

  dfv_raw <- df %>%
    dplyr::filter(.data$version == !!version)

  cov_used_attr <- if ("covariates_used" %in% names(dfv_raw)) {
    cv <- unique(stringr::str_trim(as.character(dfv_raw$covariates_used)))
    cv <- cv[!is.na(cv) & nzchar(cv)]
    if (length(cv) == 0L) NA_character_
    else if (length(cv) == 1L) cv[1L]
    else {
      # When rare sparse pairs drop an extra covariate, summarize the union
      toks <- unique(unlist(strsplit(cv[cv != "none"], ",\\s*")))
      toks <- intersect(c("Sex", "Age", "Purity"), toks)
      if (length(toks) > 0L) paste(toks, collapse = ", ") else cv[1L]
    }
  } else {
    NA_character_
  }

  dfv <- dfv_raw %>%
    dplyr::mutate(
      gene_x = stringr::str_trim(.data$gene_x),
      gene_y = stringr::str_trim(.data$gene_y)
    ) %>%
    dplyr::transmute(
      gene_x = .data$gene_x,
      gene_y = .data$gene_y,
      n      = .data$n,
      r      = .data$pearson_r,
      padj   = .data$pearson_padj
    )

  evaluable_genes <- intersect(sub_order, unique(c(dfv$gene_x, dfv$gene_y)))
  if (length(evaluable_genes) == 0L) {
    stop("No evaluable CSN subunits found for version '", version, "' in ", basename(csv_path))
  }

  n_min <- min(dfv$n, na.rm = TRUE)
  n_max <- max(dfv$n, na.rm = TRUE)

  # Enforce canonical 10x10 CSN subunit grid
  grid <- tidyr::expand_grid(gene_x = sub_order, gene_y = sub_order) %>%
    dplyr::mutate(
      key     = paste(.data$gene_x, .data$gene_y, sep = "|"),
      key_rev = paste(.data$gene_y, .data$gene_x, sep = "|")
    )

  dfv_key <- dfv %>%
    dplyr::mutate(key = paste(.data$gene_x, .data$gene_y, sep = "|")) %>%
    dplyr::select("key", "r", "padj")

  grid2 <- grid %>%
    dplyr::left_join(dfv_key, by = "key") %>%
    dplyr::left_join(
      dplyr::rename(dfv_key, key_rev = "key", r2 = "r", padj2 = "padj"),
      by = "key_rev"
    ) %>%
    dplyr::mutate(
      is_diag = .data$gene_x == .data$gene_y,
      diag_r  = ifelse(.data$is_diag & (.data$gene_x %in% evaluable_genes), 1, NA_real_),
      r       = dplyr::coalesce(.data$r, .data$r2, .data$diag_r),
      padj    = ifelse(.data$is_diag, NA_real_, dplyr::coalesce(.data$padj, .data$padj2)),
      signif  = !.data$is_diag & !is.na(.data$padj) & (.data$padj < 0.05)
    ) %>%
    dplyr::select("gene_x", "gene_y", "r", "padj", "signif") %>%
    dplyr::mutate(
      # Top-left to bottom-right identity diagonal: X left->right, Y top->bottom
      gene_x = factor(.data$gene_x, levels = sub_order),
      gene_y = factor(.data$gene_y, levels = rev(sub_order))
    )

  attr(grid2, "n_min")           <- as.integer(n_min)
  attr(grid2, "n_max")           <- as.integer(n_max)
  attr(grid2, "covariates_used") <- cov_used_attr
  grid2
}

#' Render and export correlation heatmap (TIFF, PNG, PDF)
.plot_corr_heatmap_save <- function(df_grid, title, subtitle, out_base,
                                     legend_name = "Pearson r",
                                     caption = "Dot: BH-adjusted P < 0.05; grey tile: n < 10",
                                     width = 6.8, height = 6.8, dpi = 600) {
  p <- ggplot2::ggplot(df_grid, ggplot2::aes(x = .data$gene_x, y = .data$gene_y, fill = .data$r)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.35, na.rm = FALSE) +
    ggplot2::geom_point(
      data        = df_grid[df_grid$signif, , drop = FALSE],
      mapping     = ggplot2::aes(x = .data$gene_x, y = .data$gene_y),
      inherit.aes = FALSE,
      shape       = 16,
      size        = 2.0,
      color       = "black",
      alpha       = 0.9
    ) +
    ggplot2::scale_fill_gradient2(
      low      = CELL_BLUE,
      mid      = CELL_WHITE,
      high     = CELL_RED,
      midpoint = 0,
      na.value = "grey90",
      limits   = c(-1, 1),
      oob      = scales::squish,
      name     = legend_name
    ) +
    ggplot2::scale_x_discrete(position = "top") +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      title    = title,
      subtitle = subtitle,
      caption  = caption,
      x        = NULL,
      y        = NULL
    ) +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.background  = ggplot2::element_rect(fill = "white", colour = NA),
      axis.line        = ggplot2::element_blank(),
      axis.ticks       = ggplot2::element_blank(),
      axis.text.x      = ggplot2::element_text(angle = 45, hjust = 0, vjust = 0,
                                               face = "bold", color = "black"),
      axis.text.x.top  = ggplot2::element_text(angle = 45, hjust = 0, vjust = 0,
                                               face = "bold", color = "black"),
      axis.text.y      = ggplot2::element_text(face = "bold", color = "black"),
      plot.title       = ggplot2::element_text(hjust = 0.5, face = "bold", size = 12),
      plot.subtitle    = ggplot2::element_text(hjust = 0.5, size = 9.5, color = "grey25"),
      plot.caption     = ggplot2::element_text(hjust = 0.5, size = 8.5, color = "grey35"),
      legend.title     = ggplot2::element_text(face = "bold"),
      legend.position  = "right",
      plot.margin      = ggplot2::margin(t = 8, r = 10, b = 8, l = 10, unit = "pt")
    )

  ggplot2::ggsave(paste0(out_base, ".tiff"), p,
                  width = width, height = height, dpi = dpi, compression = "lzw")
  ggplot2::ggsave(paste0(out_base, ".png"),  p,
                  width = width, height = height, dpi = dpi)
  ggplot2::ggsave(paste0(out_base, ".pdf"),  p,
                  width = width, height = height)

  message(sprintf("  Heatmap saved: %s (.tiff/.png/.pdf)", basename(out_base)))
  invisible(p)
}

# ==============================================================================
# Section 7: Execute Pairwise Correlations Across All 10 CPTAC Cohorts & Strata
# ==============================================================================

message("\n============================================================")
message("  Starting CSN subunits pairwise correlation analysis")
message("  with TP53 mutation status stratification")
message("============================================================\n")

all_results <- list()

for (ds in DATASETS) {
  tp53_lists <- get_tp53_sample_lists(ds)

  if (ds %in% DS_SKIP_TP53_STRATIFICATION) {
    strata_to_run <- "TP53_all"
    message(sprintf("[%s] Skipping TP53 stratification (< 10 MUT or WT samples)", ds))
  } else {
    strata_to_run <- TP53_STRATA
  }

  for (st in strata_to_run) {
    if (st == "TP53_all") {
      sample_sub <- NULL  # all tumor samples
    } else if (!is.null(tp53_lists)) {
      sample_sub <- tp53_lists[[st]]
      if (is.null(sample_sub) || length(sample_sub) == 0L) {
        message(sprintf("[%s|%s] No samples available for this stratum, skipping", ds, st))
        next
      }
    } else {
      message(sprintf("[%s|%s] TP53 classification unavailable, skipping", ds, st))
      next
    }

    res <- tryCatch(
      csn_pairwise_correlation_one_ds(
        ds_id         = ds,
        stratum       = st,
        sample_subset = sample_sub
      ),
      error = function(e) {
        message(sprintf("[%s|%s] ERROR: %s", ds, st, conditionMessage(e)))
        NULL
      }
    )

    if (!is.null(res)) {
      all_results[[paste(ds, st, sep = "|")]] <- res
    }
  }
}

# ==============================================================================
# Section 8: Combined Summaries, Fisher's z Comparison, and Logs
# ==============================================================================

if (length(all_results) > 0L) {
  combined <- do.call(rbind, all_results)
  rownames(combined) <- NULL

  # --- 8a. Per-stratum combined tables ---
  for (st in TP53_STRATA) {
    st_data <- combined[combined$stratum == st, , drop = FALSE]
    if (nrow(st_data) == 0L) next

    st_dir <- file.path(OUT_ROOT, st)
    dir.create(st_dir, showWarnings = FALSE, recursive = TRUE)

    combined_csv  <- file.path(st_dir, paste0("ALL_datasets_", st, "_pairwise_correlations.csv"))
    combined_xlsx <- file.path(st_dir, paste0("ALL_datasets_", st, "_pairwise_correlations.xlsx"))

    data.table::fwrite(st_data, combined_csv)
    message(sprintf("\n[%s] Combined CSV saved: %s", st, combined_csv))

    sheets_st <- lapply(
      stats::setNames(unique(st_data$version), unique(st_data$version)),
      function(ver) st_data[st_data$version == ver, , drop = FALSE]
    )
    write_styled_xlsx(sheets_st, combined_xlsx)
    message(sprintf("[%s] Combined XLSX saved: %s", st, combined_xlsx))
  }

  # --- 8b. Grand combined table across all cohorts and strata ---
  grand_csv  <- file.path(OUT_ROOT, "ALL_datasets_ALL_strata_pairwise_correlations.csv")
  grand_xlsx <- file.path(OUT_ROOT, "ALL_datasets_ALL_strata_pairwise_correlations.xlsx")

  data.table::fwrite(combined, grand_csv)
  message(sprintf("\nGrand combined CSV saved: %s", grand_csv))

  grand_sheets <- list()
  for (st in unique(combined$stratum)) {
    for (ver in unique(combined$version)) {
      sheet_name <- paste0(st, "_", ver)
      sub_data   <- combined[combined$stratum == st & combined$version == ver, , drop = FALSE]
      if (nrow(sub_data) > 0L) {
        grand_sheets[[sheet_name]] <- sub_data
      }
    }
  }
  write_styled_xlsx(grand_sheets, grand_xlsx)
  message(sprintf("Grand combined XLSX saved: %s", grand_xlsx))

  # --- 8c. Formal TP53_MUT vs TP53_WT Fisher's r-to-z comparison ---
  fisher_cmp <- compare_tp53_strata_fisher_z(combined)
  if (!is.null(fisher_cmp) && nrow(fisher_cmp) > 0L) {
    fisher_csv  <- file.path(OUT_ROOT, "ALL_datasets_TP53_MUT_vs_WT_FisherZ_comparison.csv")
    fisher_xlsx <- file.path(OUT_ROOT, "ALL_datasets_TP53_MUT_vs_WT_FisherZ_comparison.xlsx")

    data.table::fwrite(fisher_cmp, fisher_csv)
    sheets_fz <- lapply(
      stats::setNames(unique(fisher_cmp$version), unique(fisher_cmp$version)),
      function(ver) fisher_cmp[fisher_cmp$version == ver, , drop = FALSE]
    )
    write_styled_xlsx(sheets_fz, fisher_xlsx)
    message(sprintf("TP53_MUT vs TP53_WT Fisher-z comparison saved: %s (.csv/.xlsx)",
                    tools::file_path_sans_ext(fisher_csv)))
  }

  # --- 8d. Combined covariate imputation log ---
  imp_logs <- list()
  for (st in TP53_STRATA) {
    st_dir <- file.path(OUT_ROOT, st)
    if (!dir.exists(st_dir)) next
    imp_files <- list.files(
      st_dir,
      pattern    = "_covariate_imputation_log\\.csv$",
      recursive  = TRUE,
      full.names = TRUE
    )
    for (f in imp_files) {
      imp_logs[[f]] <- data.table::fread(f)
    }
  }
  if (length(imp_logs) > 0L) {
    combined_imp <- do.call(rbind, imp_logs)
    imp_combined_file <- file.path(
      OUT_ROOT,
      "ALL_datasets_ALL_strata_covariate_imputation_log.csv"
    )
    data.table::fwrite(combined_imp, imp_combined_file)
    message(sprintf("Combined imputation log saved: %s", imp_combined_file))
  }
}

# ==============================================================================
# Section 9: Generate Correlation Heatmaps
# ==============================================================================

message("\n============================================================")
message("  Generating correlation coefficient heatmaps")
message("  across all cohorts and TP53 strata")
message("============================================================\n")

versions <- c("NoCovariate", "CovariateAdj")

for (ds in DATASETS) {
  strata_to_plot <- if (ds %in% DS_SKIP_TP53_STRATIFICATION) "TP53_all" else TP53_STRATA

  for (st in strata_to_plot) {
    ds_out   <- file.path(OUT_ROOT, st, ds)
    csv_file <- file.path(ds_out, paste0(ds, "_", st, "_pairwise_correlations.csv"))

    if (!file.exists(csv_file)) {
      message(sprintf("[Heatmap] %s/%s: CSV not found, skipping", ds, st))
      next
    }

    for (ver in versions) {
      grid_result <- tryCatch(
        .build_corr_grid(csv_file, ver, CSN_SUBUNITS),
        error = function(e) {
          message(sprintf("[Heatmap] %s/%s/%s: %s", ds, st, ver, conditionMessage(e)))
          NULL
        }
      )

      if (!is.null(grid_result)) {
        n_min   <- attr(grid_result, "n_min")
        n_max   <- attr(grid_result, "n_max")
        n_label <- if (!is.null(n_min) && !is.null(n_max) && n_min == n_max) {
          sprintf("n = %d", n_max)
        } else {
          sprintf("n = %d-%d", n_min, n_max)
        }

        cov_txt   <- attr(grid_result, "covariates_used")
        title_str <- sprintf("%s | CSN Protein Co-Abundance (%s)", ds, st)
        sub_str   <- if (ver == "CovariateAdj") {
          if (!is.null(cov_txt) && !is.na(cov_txt) && nzchar(cov_txt) && cov_txt != "none") {
            sprintf("Partial Pearson r (%s adjusted; %s)", cov_txt, n_label)
          } else {
            sprintf("Partial Pearson r (no variable covariates; %s)", n_label)
          }
        } else {
          sprintf("Unadjusted Pearson r (%s)", n_label)
        }
        leg_name  <- if (ver == "CovariateAdj") "Partial\nPearson r" else "Pearson r"

        out_base <- file.path(
          ds_out,
          sprintf("%s_%s_corrcoef_heatmap_%s", .safe_fs(ds), .safe_fs(st), .safe_fs(ver))
        )

        tryCatch(
          .plot_corr_heatmap_save(grid_result, title_str, sub_str, out_base,
                                  legend_name = leg_name),
          error = function(e) {
            message(sprintf("[Heatmap] %s/%s/%s plot error: %s",
                            ds, st, ver, conditionMessage(e)))
          }
        )
      }
    }
    message(sprintf("[Heatmap] %s/%s: completed", ds, st))
  }
}

# ==============================================================================
# Section 10: Reproducibility Record (Session Info & Input MD5 Checksums)
# ==============================================================================

all_tracked_inputs <- c(
  stats::setNames(prot_paths,  paste0(names(prot_paths),  "_proteomics")),
  stats::setNames(meta_paths,  paste0(names(meta_paths),  "_meta")),
  stats::setNames(pheno_paths, paste0(names(pheno_paths), "_phenotype")),
  stats::setNames(
    file.path(TP53_DIR, paste0(DATASETS, "_TP53_classification.csv")),
    paste0(DATASETS, "_TP53_classification")
  )
)
existing_tracked <- all_tracked_inputs[file.exists(all_tracked_inputs)]

session_file <- file.path(OUT_ROOT, "sessionInfo.txt")
writeLines(
  c(
    paste("Run date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste("Project root:", BASE_DIR),
    "",
    "Input file MD5 checksums:",
    paste0("  ", names(existing_tracked), ": ", unname(tools::md5sum(existing_tracked))),
    "",
    utils::capture.output(utils::sessionInfo())
  ),
  session_file
)

message("\n============================================================")
message("  All analyses completed!")
message(sprintf("  Reproducibility record: %s", session_file))
message(sprintf("  Output directory:       %s", OUT_ROOT))
message("============================================================\n")
