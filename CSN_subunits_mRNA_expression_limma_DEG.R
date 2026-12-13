################################################################################
# CSN Subunits Protein-to-mRNA Differential Expression Pipeline (limma-trend)
#
# Description:
#   Genome-wide linear regression of tumor mRNA expression (RNA-seq RSEM UQ
#   log2) against each COP9 signalosome (CSN) subunit's PROTEIN abundance, a
#   composite CSN holocomplex protein score (CSN_SCORE), and CSN_SCORE-adjusted
#   subunit protein predictors (resid_*) across 10 CPTAC pan-cancer cohorts
#   from LinkedOmicsKB, stratified by TP53 somatic mutation status.
#
# Methodological Specifications:
#   1. Multi-omic inputs:
#      - Predictors (X): LinkedOmicsKB gene-level log2 reference-intensity-
#        normalized tumor protein abundance (*_proteomics_gene_abundance_log2_
#        reference_intensity_normalized_Tumor.txt).
#      - Response (Y): LinkedOmicsKB gene-level RSEM coding UQ 1500 log2 tumor
#        mRNA expression (*_RNAseq_gene_RSEM_coding_UQ_1500_log2_Tumor.txt).
#      - Analyses are restricted to matched tumors present in BOTH matrices.
#      - Missing expression values are NEVER imputed.
#   2. RNA-seq expression & biotype filtering (prevents eBayes variance
#      collapse and fgsea zero-tie inflation):
#      - LinkedOmicsKB RNA-seq files contain all 60,669 GENCODE genes with
#        unexpressed transcripts encoded as 0 (not NA).
#      - By default (FILTER_PROTEIN_CODING_ONLY = TRUE), restricts to expressed
#        protein-coding genes (org.Hs.eg.db GENETYPE == "protein-coding") with
#        log2(RSEM_UQ + 1) >= MIN_LOG2_EXPR (1.0) in at least
#        max(MIN_EXPR_MIN_SAMPLES, ceiling(n * MIN_EXPR_PROP)) samples (20%;
#        or in at least one TP53 arm for TP53_interaction) and strictly positive
#        variance (sd > 0). Set FILTER_PROTEIN_CODING_ONLY = FALSE to retain
#        expressed non-coding transcripts (e.g., lncRNAs) for sensitivity runs.
#   3. Linear modeling & empirical Bayes moderation (limma-trend):
#      Continuous-predictor linear models fitted via limma::lmFit() followed by
#      limma::eBayes(fit, trend = TRUE, robust = TRUE) to model the strong
#      RNA-seq mean-variance trend while protecting hyperparameters against
#      outlier genes (Law et al., 2014, Genome Biol; Ritchie et al., 2015, NAR;
#      Phipson et al., 2016, Ann Appl Stat).
#   4. Predictors:
#      - Individual CSN subunits (GPS1, COPS2-COPS8, COPS9): continuous log2
#        protein abundance (effect size logFC = mRNA log2 change per 1 log2-unit
#        increase in subunit protein abundance).
#      - CSN_SCORE: PC1 of cross-sample z-scored CSN subunit protein abundances
#        (mutually exclusive paralogs COPS7A and COPS7B averaged into COPS7*
#        prior to PCA; sparse/all-NA protein subunits with < 30% or < 10 valid
#        observations excluded prior to PCA; PC1 sign aligned to mean z-score).
#      - resid_<SUBUNIT>: individual subunit protein abundance adjusted for
#        CSN_SCORE to isolate subunit-specific transcriptional associations.
#      - Unlike protein-on-protein regression, cis protein-to-mRNA regression
#        has non-zero residual variance; cis CSN subunit mRNAs are retained in
#        lmFit() and flagged with `is_predictor = TRUE` (the predictor subunit
#        mRNA for individual subunits; all CSN subunit mRNAs for CSN_SCORE and
#        resid_* models) so downstream GSEA excludes cis CSN coupling artifacts.
#   5. Covariates & missing covariate handling:
#      Adjusted for Sex, Age, and Tumor Purity (WES_purity). Missing covariates
#      within each cohort/stratum are imputed prior to model fitting (Sex: mode;
#      Age: median; WES_purity: median) and audited in per-stratum and combined
#      logs. Constant or all-NA covariates (e.g., Sex in BRCA, OV, UCEC) are
#      dropped automatically.
#   6. TP53 stratification & interaction modeling:
#      Consumes <CANCER>_TP53_classification.csv from
#      classify_TP53_mutation_for_linkedomicskb.R. Cohorts with < 10 samples
#      in TP53_MUT or TP53_WT (CCRCC, LSCC, OV) are analyzed in TP53_all only.
#      In TP53_interaction (union of MUT and WT):
#      - Base formula: ~ csn_abundance * TP53_status + covariates (WT reference).
#      - resid_* formula: ~ csn_abundance * TP53_status +
#        csn_score_cov * TP53_status + covariates, including the
#        csn_score_cov:TP53_status interaction to prevent omitted-interaction
#        confounding (Keller, 2014, Biol Psychiatry).
#      - Enforces >= 10 valid predictor samples in BOTH TP53_MUT and TP53_WT.
#   7. Multiple testing & sample counts:
#      Benjamini-Hochberg (BH) FDR is computed strictly across estimable
#      non-predictor target mRNAs (`!is_predictor`) per (dataset, stratum,
#      predictor). Output records per-gene non-missing count (`n_samples`),
#      predictor-level cohort size (`n_samples_total`), expressed sample count
#      (`n_expressed`), and residual degrees of freedom (`df_residual`).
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

# Load Bioconductor annotation packages BEFORE dplyr so tidyverse verbs
# (select, filter, rename, first) remain unmasked.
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
        "BRCA_RNAseq_gene_RSEM_coding_UQ_1500_log2_Tumor.txt"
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
    "Could not locate CPTAC proteomics and RNA-seq directories relative to ",
    "current working directory (", getwd(), "). Please open ",
    "CSN_CPTAC_linkedomicskb.Rproj or setwd() to the project root before ",
    "running this script.",
    call. = FALSE
  )
}

BASE_DIR <- resolve_base_path()
OUT_ROOT <- file.path(BASE_DIR, "CSN_subunits_mRNA_expression_limma_DEG")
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

# Cohorts excluded from TP53 stratification (< 10 samples in MUT or WT):
#   CCRCC: 5 TP53_MUT / 98 TP53_WT
#   LSCC:  103 TP53_MUT / 5 TP53_WT
#   OV:    77 TP53_MUT / 5 TP53_WT
DS_SKIP_TP53_STRATIFICATION <- c("CCRCC", "LSCC", "OV")

# ---- 1a. Filtering and modeling thresholds -----------------------------------

# RNA-seq expression filter (Option 4 publication default):
# Restrict to expressed protein-coding genes with log2(RSEM_UQ + 1) >= 1.0 in
# at least 20% of tumors (min 3 tumors in small strata; or in at least one arm
# for TP53_interaction) and strictly positive variance (sd > 0).
FILTER_PROTEIN_CODING_ONLY <- TRUE # Set FALSE to retain expressed ncRNAs/lncRNAs
MIN_LOG2_EXPR              <- 1.0  # log2(RSEM_UQ + 1) detection threshold
MIN_EXPR_PROP              <- 0.20 # minimum expressed proportion of samples
MIN_EXPR_MIN_SAMPLES       <- 3L   # floor for small strata (e.g., HNSCC TP53_WT n=13)

# General sample & non-missingness thresholds (aligned with proteomics pipeline)
MIN_SAMPLES_PER_PREDICTOR  <- 10L  # minimum valid samples per predictor
MIN_SAMPLES_PER_ARM        <- 10L  # minimum valid samples per TP53 arm in interaction
MIN_SAMPLES_PER_GENE       <- 10L  # minimum non-NA observations per gene
MIN_NONMISSING_PROP        <- 0.30 # minimum non-NA proportion per gene / PCA subunit
MIN_GENE_SAMPLES_PER_ARM   <- 5L   # minimum non-NA observations per TP53 arm
MIN_CSN_MEMBERS_FOR_PCA    <- 5L   # minimum non-missing CSN protein subunits for CSN_SCORE

# ---- 1b. Optional combined CSV toggles ---------------------------------------
# Per-predictor CSVs are always saved and consumed directly by GSEA.R.
SAVE_PER_DATASET_COMBINED <- FALSE
SAVE_PER_STRATUM_COMBINED <- FALSE
SAVE_GRAND_COMBINED       <- FALSE

# Validate required input files upfront
prot_paths <- setNames(
  file.path(
    BASE_DIR, DATASETS,
    paste0(DATASETS, "_proteomics_gene_abundance_log2_reference_intensity_normalized_Tumor.txt")
  ),
  DATASETS
)
mrna_paths <- setNames(
  file.path(
    BASE_DIR, DATASETS,
    paste0(DATASETS, "_RNAseq_gene_RSEM_coding_UQ_1500_log2_Tumor.txt")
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
  mrna_paths[!file.exists(mrna_paths)],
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

# ==============================================================================
# Section 2: Ensembl-to-Symbol & Biotype Annotation via org.Hs.eg.db
# ==============================================================================

message("[Mapping] Building Ensembl gene ID to HGNC symbol and biotype mapping ...")

all_ensembl_map <- suppressMessages(AnnotationDbi::select(
  org.Hs.eg.db,
  keys    = AnnotationDbi::keys(org.Hs.eg.db, keytype = "ENSEMBL"),
  columns = c("ENSEMBL", "SYMBOL", "GENETYPE"),
  keytype = "ENSEMBL"
))
all_ensembl_map <- all_ensembl_map[!is.na(all_ensembl_map$SYMBOL), ]

# For 1:many Ensembl-to-Symbol mappings, deterministically prefer protein-coding
# canonical symbols over LOC*/antisense aliases.
is_pc_row <- !is.na(all_ensembl_map$GENETYPE) & (all_ensembl_map$GENETYPE == "protein-coding")
is_loc_row <- grepl("^LOC[0-9]+$", all_ensembl_map$SYMBOL)
all_ensembl_map <- all_ensembl_map[order(!is_pc_row, is_loc_row, all_ensembl_map$SYMBOL), ]
all_ensembl_map <- all_ensembl_map[!duplicated(all_ensembl_map$ENSEMBL), ]

ensembl_to_symbol  <- setNames(all_ensembl_map$SYMBOL,   all_ensembl_map$ENSEMBL)
ensembl_to_biotype <- setNames(all_ensembl_map$GENETYPE, all_ensembl_map$ENSEMBL)

message(sprintf(
  "[Mapping] Built mapping for %d Ensembl IDs (%d protein-coding)",
  length(ensembl_to_symbol),
  sum(ensembl_to_biotype == "protein-coding", na.rm = TRUE)
))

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

#' Impute missing clinical/histological covariates (Sex: mode; Age & Purity: median)
impute_covariates <- function(cov_df) {
  log_entries <- list()

  # Sex: numeric binary (Female = 0, Male = 1); preserve numeric type on imputation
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

  # Age: continuous numeric; median imputation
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

  # Tumor purity (WES_purity): continuous numeric; median imputation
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
  if (!all(c("sample_id", "wt", "mt") %in% names(tp53_df))) {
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
#'
#' Identical to CSN_subunits_protein_abundance_limma_DEG.R: excludes sparse or
#' all-NA protein subunits before PCA so that e.g. COPS9 in PDAC/COAD never
#' triggers NaN errors or inconsistent fallback algorithms.
build_csn_score <- function(mat0,
                            subunits            = CSN_SUBUNITS,
                            combine_7AB         = TRUE,
                            min_members         = MIN_CSN_MEMBERS_FOR_PCA,
                            min_samples_pca     = MIN_SAMPLES_PER_PREDICTOR,
                            min_samples_subunit = MIN_SAMPLES_PER_GENE,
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

  sc       <- pc$x[, 1]
  loadings <- pc$rotation[, 1]

  ref_mean <- colMeans(X, na.rm = TRUE)
  rr <- suppressWarnings(stats::cor(sc, ref_mean, use = "pairwise.complete.obs"))
  if (is.finite(rr) && rr < 0) {
    sc       <- -sc
    loadings <- -loadings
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
    pc1_loadings           = load_str,
    stringsAsFactors       = FALSE
  )

  list(score = s_out, diagnostics = diag_df)
}

# ==============================================================================
# Section 4: Main Analysis Function (One Cohort x One TP53 Stratum)
# ==============================================================================

run_limma_mrna_deg_one_dataset <- function(
    ds_id,
    stratum        = "TP53_all",
    sample_subset  = NULL,
    tp53_lists     = NULL,
    base_dir       = BASE_DIR,
    out_root       = OUT_ROOT,
    subunits       = CSN_SUBUNITS,
    ens2sym        = ensembl_to_symbol,
    ens2bio        = ensembl_to_biotype,
    sym2ens        = symbol_to_ensembl,
    coding_only    = FILTER_PROTEIN_CODING_ONLY,
    min_log2_expr  = MIN_LOG2_EXPR,
    min_expr_prop  = MIN_EXPR_PROP,
    min_expr_min_n = MIN_EXPR_MIN_SAMPLES,
    min_n_pred     = MIN_SAMPLES_PER_PREDICTOR,
    min_n_arm      = MIN_SAMPLES_PER_ARM,
    min_n_gene     = MIN_SAMPLES_PER_GENE,
    min_prop       = MIN_NONMISSING_PROP,
    min_gene_arm   = MIN_GENE_SAMPLES_PER_ARM
) {

  ds_dir <- file.path(base_dir, ds_id)
  ds_out <- file.path(out_root, stratum, ds_id)
  dir.create(ds_out, recursive = TRUE, showWarnings = FALSE)

  message(sprintf("\n========== Processing dataset: %s | Stratum: %s ==========",
                  ds_id, stratum))

  # --- 4a. Read proteomics matrix (predictors) ------------------------------

  prot_file <- file.path(
    ds_dir,
    paste0(ds_id, "_proteomics_gene_abundance_log2_reference_intensity_normalized_Tumor.txt")
  )
  if (!file.exists(prot_file)) {
    message(sprintf("[%s|%s] Proteomics file not found: %s", ds_id, stratum, basename(prot_file)))
    return(invisible(NULL))
  }

  prot_dt <- data.table::fread(prot_file, header = TRUE, check.names = FALSE)
  prot_idx_col <- names(prot_dt)[1]
  prot_ensembl_ids_raw  <- as.character(prot_dt[[prot_idx_col]])
  prot_ensembl_ids_base <- sub("\\.[0-9]+$", "", prot_ensembl_ids_raw)
  prot_sample_ids       <- setdiff(names(prot_dt), prot_idx_col)

  prot_mat <- as.matrix(prot_dt[, ..prot_sample_ids])
  rownames(prot_mat) <- prot_ensembl_ids_raw
  storage.mode(prot_mat) <- "double"
  prot_mat[!is.finite(prot_mat)] <- NA_real_

  # --- 4b. Read mRNA expression matrix (response) ---------------------------

  mrna_file <- file.path(
    ds_dir,
    paste0(ds_id, "_RNAseq_gene_RSEM_coding_UQ_1500_log2_Tumor.txt")
  )
  if (!file.exists(mrna_file)) {
    message(sprintf("[%s|%s] mRNA file not found: %s", ds_id, stratum, basename(mrna_file)))
    return(invisible(NULL))
  }

  mrna_dt <- data.table::fread(mrna_file, header = TRUE, check.names = FALSE)
  mrna_idx_col <- names(mrna_dt)[1]
  mrna_ensembl_ids_raw  <- as.character(mrna_dt[[mrna_idx_col]])
  mrna_ensembl_ids_base <- sub("\\.[0-9]+$", "", mrna_ensembl_ids_raw)

  mrna_gene_symbols <- ens2sym[mrna_ensembl_ids_base]
  mrna_gene_symbols[is.na(mrna_gene_symbols)] <- mrna_ensembl_ids_raw[is.na(mrna_gene_symbols)]
  names(mrna_gene_symbols) <- mrna_ensembl_ids_raw

  mrna_biotypes <- ens2bio[mrna_ensembl_ids_base]
  mrna_biotypes[is.na(mrna_biotypes)] <- "unmapped"
  names(mrna_biotypes) <- mrna_ensembl_ids_raw

  mrna_sample_ids <- setdiff(names(mrna_dt), mrna_idx_col)
  mrna_mat <- as.matrix(mrna_dt[, ..mrna_sample_ids])
  rownames(mrna_mat) <- mrna_ensembl_ids_raw
  storage.mode(mrna_mat) <- "double"
  mrna_mat[!is.finite(mrna_mat)] <- NA_real_

  # Optional upfront biotype restriction (Option 4 default: protein-coding only)
  n_raw_mrna <- nrow(mrna_mat)
  if (coding_only) {
    keep_pc <- (mrna_biotypes == "protein-coding")
    mrna_mat <- mrna_mat[keep_pc, , drop = FALSE]
    message(sprintf("[%s|%s] Biotype filter (protein-coding): %d / %d mRNA genes retained",
                    ds_id, stratum, nrow(mrna_mat), n_raw_mrna))
  } else {
    message(sprintf("[%s|%s] Biotype filter disabled (all biotypes): %d mRNA genes loaded",
                    ds_id, stratum, nrow(mrna_mat)))
  }

  # --- 4c. Intersect proteomics and mRNA samples, then apply TP53 stratum ---

  common_samples <- intersect(prot_sample_ids, mrna_sample_ids)
  message(sprintf("[%s|%s] Matched proteomics + mRNA tumors: %d (prot=%d, mRNA=%d)",
                  ds_id, stratum, length(common_samples),
                  length(prot_sample_ids), length(mrna_sample_ids)))

  if (length(common_samples) < min_n_pred) {
    message(sprintf("[%s|%s] Fewer than %d matched samples, skip", ds_id, stratum, min_n_pred))
    return(invisible(NULL))
  }

  prot_mat <- prot_mat[, common_samples, drop = FALSE]
  mrna_mat <- mrna_mat[, common_samples, drop = FALSE]
  all_sample_ids <- common_samples

  if (!is.null(sample_subset)) {
    sam_stratum <- intersect(sample_subset, all_sample_ids)
    if (length(sam_stratum) < min_n_pred) {
      message(sprintf("[%s|%s] Only %d samples after TP53 subsetting (need >= %d), skip",
                      ds_id, stratum, length(sam_stratum), min_n_pred))
      return(invisible(NULL))
    }
    prot_mat <- prot_mat[, sam_stratum, drop = FALSE]
    mrna_mat <- mrna_mat[, sam_stratum, drop = FALSE]
    all_sample_ids <- sam_stratum
  }

  message(sprintf("[%s|%s] Final matched tumor count: %d", ds_id, stratum, length(all_sample_ids)))

  # --- 4d. Identify CSN subunit rows in proteomics matrix -------------------

  csn_row_map <- list()
  for (sub in subunits) {
    ens_id <- unname(sym2ens[sub])
    if (is.na(ens_id)) next
    hit <- which(prot_ensembl_ids_base == ens_id)
    if (length(hit) == 0L) {
      message(sprintf("[%s|%s] CSN subunit %s (%s): not found in proteomics data",
                      ds_id, stratum, sub, ens_id))
      next
    }
    csn_row_map[[sub]] <- hit[1]
  }

  if (length(csn_row_map) == 0L) {
    message(sprintf("[%s|%s] No CSN subunits found in proteomics data, skip", ds_id, stratum))
    return(invisible(NULL))
  }

  present_sub <- names(csn_row_map)
  message(sprintf("[%s|%s] Found %d / %d CSN protein subunits: %s",
                  ds_id, stratum, length(present_sub), length(subunits),
                  paste(present_sub, collapse = ", ")))

  mat0_csn <- prot_mat[unlist(csn_row_map), , drop = FALSE]
  rownames(mat0_csn) <- present_sub
  storage.mode(mat0_csn) <- "double"

  # --- 4e. Read and impute clinical/histological covariates -----------------

  meta_file <- file.path(ds_dir, paste0(ds_id, "_meta.txt"))
  meta_dt   <- data.table::fread(meta_file, header = TRUE, check.names = FALSE)
  if (nrow(meta_dt) > 0 && meta_dt[[1]][1] == "data_type") {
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
  data.table::fwrite(
    imp_log_df,
    file.path(ds_out, paste0(ds_id, "_", stratum, "_covariate_imputation_log.csv"))
  )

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

  # --- 4f. Build protein predictor list: subunits + CSN_SCORE + resid_* -----

  csn_res <- build_csn_score(
    mat0                = mat0_csn,
    subunits            = present_sub,
    combine_7AB         = TRUE,
    min_members         = MIN_CSN_MEMBERS_FOR_PCA,
    min_samples_pca     = min_n_pred,
    min_samples_subunit = min_n_gene,
    min_prop_subunit    = min_prop
  )
  csn_score_vec <- csn_res$score
  csn_diag_df   <- cbind(
    data.frame(dataset = ds_id, stratum = stratum, stringsAsFactors = FALSE),
    csn_res$diagnostics
  )

  csn_score_valid <- sum(is.finite(csn_score_vec))
  message(sprintf(
    "[%s|%s] CSN_SCORE (protein) computed: %d / %d samples | subunits used=%d (%s) | PC1=%.1f%%",
    ds_id, stratum, csn_score_valid, length(csn_score_vec),
    csn_diag_df$n_subunits_used, csn_diag_df$subunits_used,
    csn_diag_df$pc1_var_explained_pct
  ))
  if (nzchar(csn_diag_df$subunits_excluded)) {
    message(sprintf("[%s|%s] Protein subunits excluded from CSN_SCORE PCA (sparse/constant): %s",
                    ds_id, stratum, csn_diag_df$subunits_excluded))
  }

  predictor_list <- list()
  for (sub in present_sub) {
    v <- as.numeric(prot_mat[csn_row_map[[sub]], ])
    names(v) <- all_sample_ids
    predictor_list[[sub]] <- v
  }

  csn_score_available <- (csn_score_valid >= min_n_pred)
  if (csn_score_available) {
    predictor_list[["CSN_SCORE"]] <- csn_score_vec
    for (sub in present_sub) {
      predictor_list[[paste0("resid_", sub)]] <- predictor_list[[sub]]
    }
    message(sprintf("[%s|%s] Added CSN_SCORE and %d resid_* protein predictors",
                    ds_id, stratum, length(present_sub)))
  } else {
    message(sprintf("[%s|%s] CSN_SCORE has < %d valid samples; skipping CSN_SCORE and resid_*",
                    ds_id, stratum, min_n_pred))
  }

  all_csn_ensembl_base <- unname(sub("\\.[0-9]+$", "", prot_ensembl_ids_raw[unlist(csn_row_map)]))

  # --- 4g. Run limma-trend for each protein predictor -> mRNA response ------

  all_deg_results <- list()
  vif_records     <- list()

  for (pred_name in names(predictor_list)) {
    message(sprintf("\n  [%s|%s | %s] Running limma-trend mRNA DEG analysis ...",
                    ds_id, stratum, pred_name))

    is_resid_predictor <- startsWith(pred_name, "resid_")
    base_sub <- if (is_resid_predictor) sub("^resid_", "", pred_name) else pred_name
    pred_vec <- predictor_list[[pred_name]]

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
      message(sprintf("  [%s|%s | %s] Samples used: %d (MUT=%d, WT=%d)",
                      ds_id, stratum, pred_name, length(sam_use), length(sam_mut), length(sam_wt)))
    } else {
      message(sprintf("  [%s|%s | %s] Samples used: %d / %d",
                      ds_id, stratum, pred_name, length(sam_use), length(all_sample_ids)))
    }

    mrna_sub <- mrna_mat[, sam_use, drop = FALSE]
    pred_sub <- pred_vec[sam_use]

    if (!is.finite(stats::sd(pred_sub)) || stats::sd(pred_sub) == 0) {
      message(sprintf("  [%s|%s | %s] Predictor has zero variance on valid samples, skip",
                      ds_id, stratum, pred_name))
      next
    }

    # RNA-seq expression, non-missingness, and positive-variance filtering:
    # Eliminates unexpressed all-zero and noise-level transcripts that otherwise
    # collapse limma eBayes df.prior/s2.prior and inject tied t=0 genes into fgsea.
    n_nonmissing <- rowSums(is.finite(mrna_sub))
    na_thresh    <- max(min_n_gene, ceiling(length(sam_use) * min_prop))
    pass_nonna   <- (n_nonmissing >= na_thresh)

    n_expr_all   <- rowSums(mrna_sub >= min_log2_expr, na.rm = TRUE)
    expr_thresh  <- max(min_expr_min_n, ceiling(length(sam_use) * min_expr_prop))

    if (stratum == "TP53_interaction") {
      # Non-NA check in both arms (guard against hypothetical RNA-seq NAs)
      n_nonna_mut <- rowSums(is.finite(mrna_sub[, sam_mut, drop = FALSE]))
      n_nonna_wt  <- rowSums(is.finite(mrna_sub[, sam_wt,  drop = FALSE]))
      pass_nonna  <- pass_nonna &
        (n_nonna_mut >= max(min_gene_arm, ceiling(length(sam_mut) * min_prop))) &
        (n_nonna_wt  >= max(min_gene_arm, ceiling(length(sam_wt)  * min_prop)))

      # Biological expression check: expressed in >= 20% of overall tumors OR
      # >= 20% of EITHER TP53_MUT or TP53_WT (preserves arm-specific expressed genes)
      n_expr_mut <- rowSums(mrna_sub[, sam_mut, drop = FALSE] >= min_log2_expr, na.rm = TRUE)
      n_expr_wt  <- rowSums(mrna_sub[, sam_wt,  drop = FALSE] >= min_log2_expr, na.rm = TRUE)
      pass_expr  <- (n_expr_all >= expr_thresh) |
        (n_expr_mut >= max(min_expr_min_n, ceiling(length(sam_mut) * min_expr_prop))) |
        (n_expr_wt  >= max(min_expr_min_n, ceiling(length(sam_wt)  * min_expr_prop)))
    } else {
      pass_expr <- (n_expr_all >= expr_thresh)
    }

    row_sd  <- apply(mrna_sub, 1, stats::sd, na.rm = TRUE)
    pass_sd <- is.finite(row_sd) & (row_sd > 0)

    gene_keep <- pass_nonna & pass_expr & pass_sd
    mrna_sub  <- mrna_sub[gene_keep, , drop = FALSE]

    message(sprintf(
      "  [%s|%s | %s] Expressed mRNA genes retained (log2 >= %.1f in >= %d samples & sd > 0): %d / %d",
      ds_id, stratum, pred_name, min_log2_expr, expr_thresh,
      nrow(mrna_sub), length(gene_keep)
    ))

    if (nrow(mrna_sub) == 0L) {
      message(sprintf("  [%s|%s | %s] No mRNA genes passed expression filter, skip",
                      ds_id, stratum, pred_name))
      next
    }

    n_valid_per_gene <- rowSums(is.finite(mrna_sub))
    names(n_valid_per_gene) <- rownames(mrna_sub)
    n_expr_per_gene  <- rowSums(mrna_sub >= min_log2_expr, na.rm = TRUE)
    names(n_expr_per_gene) <- rownames(mrna_sub)

    # Build design data.frame
    design_df <- data.frame(
      csn_abundance = pred_sub,
      row.names     = sam_use,
      check.names   = FALSE
    )

    if (is_resid_predictor) {
      csn_sub <- csn_score_vec[sam_use]
      design_df$csn_score_cov <- csn_sub

      r_sub_csn <- suppressWarnings(stats::cor(pred_sub, csn_sub))
      vif_val   <- if (is.finite(r_sub_csn) && abs(r_sub_csn) < 1) {
        1 / (1 - r_sub_csn^2)
      } else {
        Inf
      }
      vif_records[[pred_name]] <- data.frame(
        dataset       = ds_id,
        stratum       = stratum,
        predictor     = pred_name,
        n_samples     = length(sam_use),
        cor_with_CSN  = round(r_sub_csn, 4),
        vif_bivariate = round(vif_val, 3),
        stringsAsFactors = FALSE
      )
    }

    if (stratum == "TP53_interaction") {
      tp53_stat <- rep(NA_character_, length(sam_use))
      tp53_stat[sam_use %in% tp53_lists$TP53_MUT] <- "MUT"
      tp53_stat[sam_use %in% tp53_lists$TP53_WT]  <- "WT"
      design_df$TP53_status <- factor(tp53_stat, levels = c("WT", "MUT"))
    }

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

    # Include csn_score_cov * TP53_status for resid_* interaction models
    # to eliminate omitted-interaction confounding (Keller 2014).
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

    qr_design <- qr(design_mat)
    if (qr_design$rank < ncol(design_mat)) {
      message(sprintf(
        "  [%s|%s | %s] Warning: design matrix rank-deficient (%d / %d cols); dropping dependent columns",
        ds_id, stratum, pred_name, qr_design$rank, ncol(design_mat)
      ))
      keep_cols  <- sort(qr_design$pivot[seq_len(qr_design$rank)])
      design_mat <- design_mat[, keep_cols, drop = FALSE]
    }

    if (nrow(design_mat) - ncol(design_mat) < 3L) {
      message(sprintf("  [%s|%s | %s] Residual df < 3 (%d samples, %d params), skip",
                      ds_id, stratum, pred_name, nrow(design_mat), ncol(design_mat)))
      next
    }

    message(sprintf("  [%s|%s | %s] Formula: %s", ds_id, stratum, pred_name, form_str))

    # Fit linear model with limma-trend + robust empirical Bayes moderation
    fit <- limma::lmFit(mrna_sub, design_mat)
    fit <- limma::eBayes(fit, trend = TRUE, robust = TRUE)

    if (stratum == "TP53_interaction") {
      coef_match <- grep(
        "^csn_abundance:TP53_status|^TP53_status[^:]*:csn_abundance$",
        colnames(fit$coefficients),
        value = TRUE
      )
      coef_name <- if (length(coef_match) > 0L) coef_match[1] else "MISSING_INTERACTION"
    } else {
      coef_name <- "csn_abundance"
    }

    if (!(coef_name %in% colnames(fit$coefficients))) {
      message(sprintf("  [%s|%s | %s] Target coefficient '%s' not estimable, skip",
                      ds_id, stratum, pred_name, coef_name))
      next
    }

    tt <- limma::topTable(
      fit,
      coef          = coef_name,
      number        = Inf,
      sort.by       = "none",
      adjust.method = "BH"
    )

    estimable <- is.finite(tt$logFC) & is.finite(tt$t) & is.finite(tt$P.Value)
    n_unest   <- sum(!estimable)
    if (n_unest > 0L) {
      message(sprintf("  [%s|%s | %s] Dropped %d gene(s) with non-estimable coefficient",
                      ds_id, stratum, pred_name, n_unest))
      tt <- tt[estimable, , drop = FALSE]
    }

    if (nrow(tt) == 0L) {
      message(sprintf("  [%s|%s | %s] No estimable mRNA genes, skip",
                      ds_id, stratum, pred_name))
      next
    }

    matched_ensembl_raw  <- rownames(tt)
    matched_symbols      <- unname(mrna_gene_symbols[matched_ensembl_raw])
    matched_ensembl_base <- sub("\\.[0-9]+$", "", matched_ensembl_raw)

    # Flag cis predictor mRNA(s):
    #   - Individual subunit: cis mRNA of that subunit
    #   - CSN_SCORE / resid_*: all CSN subunit mRNAs (all CSN protein subunits
    #     enter the CSN_SCORE predictor/covariate construct)
    if (pred_name == "CSN_SCORE" || is_resid_predictor) {
      is_pred_flag <- (matched_ensembl_base %in% all_csn_ensembl_base)
    } else {
      pred_ens_base <- sub("\\.[0-9]+$", "", prot_ensembl_ids_raw[csn_row_map[[base_sub]]])
      is_pred_flag  <- (matched_ensembl_base == pred_ens_base)
    }

    # Compute BH FDR strictly over non-predictor target mRNAs
    bh_fdr_vec <- rep(NA_real_, nrow(tt))
    target_idx <- which(!is_pred_flag)
    if (length(target_idx) > 0L) {
      bh_fdr_vec[target_idx] <- stats::p.adjust(tt$P.Value[target_idx], method = "BH")
    }

    df_res_vec <- fit$df.residual
    names(df_res_vec) <- rownames(fit$coefficients)

    result_df <- data.frame(
      dataset          = ds_id,
      stratum          = stratum,
      csn_subunit      = pred_name,
      ensembl_id       = matched_ensembl_raw,
      ensembl_id_base  = matched_ensembl_base,
      gene_symbol      = matched_symbols,
      logFC            = tt$logFC,
      AveExpr          = tt$AveExpr,
      t_statistic      = tt$t,
      p_value          = tt$P.Value,
      BH_FDR           = bh_fdr_vec,
      B_statistic      = tt$B,
      n_samples        = as.integer(n_valid_per_gene[matched_ensembl_raw]),
      n_samples_total  = as.integer(length(sam_use)),
      n_expressed      = as.integer(n_expr_per_gene[matched_ensembl_raw]),
      df_residual      = as.numeric(df_res_vec[matched_ensembl_raw]),
      is_predictor     = is_pred_flag,
      stringsAsFactors = FALSE,
      check.names      = FALSE
    )

    result_df <- result_df[order(result_df$p_value), ]
    rownames(result_df) <- NULL

    n_tested  <- sum(!result_df$is_predictor)
    n_sig_005 <- sum(!result_df$is_predictor & result_df$BH_FDR < 0.05, na.rm = TRUE)
    n_sig_010 <- sum(!result_df$is_predictor & result_df$BH_FDR < 0.10, na.rm = TRUE)
    n_sig_025 <- sum(!result_df$is_predictor & result_df$BH_FDR < 0.25, na.rm = TRUE)
    message(sprintf(
      "  [%s|%s | %s] Tested (non-predictor): %d | BH FDR < 0.05: %d | < 0.10: %d | < 0.25: %d",
      ds_id, stratum, pred_name, n_tested, n_sig_005, n_sig_010, n_sig_025
    ))

    all_deg_results[[pred_name]] <- result_df

    per_sub_file <- file.path(
      ds_out,
      paste0(ds_id, "_", stratum, "_limma_DEG_predictor_", pred_name, ".csv")
    )
    data.table::fwrite(result_df, per_sub_file)
  }

  # --- 4h. Optional per-dataset combined output & diagnostics ---------------

  combined_out <- NULL
  if (length(all_deg_results) > 0L) {
    combined_out <- data.table::rbindlist(all_deg_results, use.names = TRUE, fill = TRUE)
    if (SAVE_PER_DATASET_COMBINED) {
      combined_file <- file.path(
        ds_out,
        paste0(ds_id, "_", stratum, "_limma_DEG_all_predictors.csv")
      )
      data.table::fwrite(combined_out, combined_file)
      message(sprintf("\n[%s|%s] Combined CSV saved: %s",
                      ds_id, stratum, basename(combined_file)))
    }
  } else {
    message(sprintf("\n[%s|%s] No mRNA DEG results generated for any predictor", ds_id, stratum))
  }

  vif_df <- if (length(vif_records) > 0L) {
    as.data.frame(data.table::rbindlist(vif_records, use.names = TRUE))
  } else {
    NULL
  }

  invisible(list(
    results  = if (!is.null(combined_out)) as.data.frame(combined_out) else NULL,
    pca_diag = csn_diag_df,
    vif_diag = vif_df,
    imp_log  = imp_log_df
  ))
}

# ==============================================================================
# Section 5: Run Across All Cohorts and TP53 Strata
# ==============================================================================

message("\n============================================================")
message("  CSN Subunits Protein-to-mRNA Limma-Trend DEG Pipeline")
message("  Project root   : ", BASE_DIR)
message("  Output root    : ", OUT_ROOT)
message("  Predictors (X) : CSN subunit protein abundance + CSN_SCORE + resid_*")
message("  Response   (Y) : mRNA expression (RSEM coding UQ 1500 log2)")
message(sprintf(
  "  mRNA filter    : protein_coding_only=%s | log2 >= %.1f in >= %.0f%% samples (min %d) & sd > 0",
  FILTER_PROTEIN_CODING_ONLY, MIN_LOG2_EXPR, 100 * MIN_EXPR_PROP, MIN_EXPR_MIN_SAMPLES
))
message("  eBayes mode    : trend = TRUE, robust = TRUE")
message("  Covariates     : Sex, Age, Tumor Purity (WES_purity)")
message("  Stratification : TP53 somatic mutation status")
message("============================================================\n")

all_results  <- list()
all_pca_diag <- list()
all_vif_diag <- list()
all_imp_logs <- list()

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
      run_limma_mrna_deg_one_dataset(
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
      if (!is.null(out$results))  all_results[[key]]  <- out$results
      if (!is.null(out$pca_diag)) all_pca_diag[[key]] <- out$pca_diag
      if (!is.null(out$vif_diag)) all_vif_diag[[key]] <- out$vif_diag
      if (!is.null(out$imp_log))  all_imp_logs[[key]] <- out$imp_log
    }
  }
}

# ==============================================================================
# Section 6: Grand Summaries, Optional Combined CSVs, and Diagnostics
# ==============================================================================

if (length(all_results) > 0L) {
  grand_combined <- data.table::rbindlist(all_results, use.names = TRUE, fill = TRUE)

  if (SAVE_PER_STRATUM_COMBINED) {
    for (st in TP53_STRATA) {
      st_data <- grand_combined[stratum == st]
      if (nrow(st_data) == 0L) next
      st_dir <- file.path(OUT_ROOT, st)
      dir.create(st_dir, showWarnings = FALSE, recursive = TRUE)
      data.table::fwrite(
        st_data,
        file.path(st_dir, paste0("ALL_datasets_", st, "_limma_DEG_all_predictors.csv"))
      )
    }
  }

  if (SAVE_GRAND_COMBINED) {
    data.table::fwrite(
      grand_combined,
      file.path(OUT_ROOT, "ALL_datasets_ALL_strata_limma_DEG_all_predictors.csv")
    )
  }

  summary_df <- as.data.frame(grand_combined) %>%
    dplyr::filter(!is_predictor) %>%
    dplyr::group_by(dataset, stratum, csn_subunit) %>%
    dplyr::summarise(
      n_genes_tested  = sum(is.finite(p_value)),
      median_n_valid  = stats::median(n_samples, na.rm = TRUE),
      n_samples       = dplyr::first(n_samples_total),
      n_sig_FDR_0.05  = sum(BH_FDR < 0.05, na.rm = TRUE),
      n_sig_FDR_0.10  = sum(BH_FDR < 0.10, na.rm = TRUE),
      n_sig_FDR_0.25  = sum(BH_FDR < 0.25, na.rm = TRUE),
      n_up_FDR_0.05   = sum(BH_FDR < 0.05 & logFC > 0, na.rm = TRUE),
      n_down_FDR_0.05 = sum(BH_FDR < 0.05 & logFC < 0, na.rm = TRUE),
      .groups = "drop"
    )

  summary_file <- file.path(OUT_ROOT, "ALL_datasets_ALL_strata_limma_DEG_summary.csv")
  data.table::fwrite(summary_df, summary_file)
  message(sprintf("Summary CSV saved: %s", summary_file))

  for (st in TP53_STRATA) {
    st_summary <- summary_df[summary_df$stratum == st, , drop = FALSE]
    if (nrow(st_summary) == 0L) next
    st_dir <- file.path(OUT_ROOT, st)
    dir.create(st_dir, showWarnings = FALSE, recursive = TRUE)
    data.table::fwrite(
      st_summary,
      file.path(st_dir, paste0("ALL_datasets_", st, "_limma_DEG_summary.csv"))
    )
  }

  message("\n========== mRNA DEG Analysis Summary (excluding predictor constructs) ==========")
  print(as.data.frame(summary_df), row.names = FALSE)
}

# Save combined covariate imputation log from in-memory results (no repeat-run doubling)
if (length(all_imp_logs) > 0L) {
  combined_imp <- data.table::rbindlist(all_imp_logs, use.names = TRUE, fill = TRUE)
  data.table::fwrite(
    combined_imp,
    file.path(OUT_ROOT, "ALL_datasets_ALL_strata_covariate_imputation_log.csv")
  )
}

if (length(all_pca_diag) > 0L) {
  pca_diag_all <- data.table::rbindlist(all_pca_diag, use.names = TRUE, fill = TRUE)
  data.table::fwrite(pca_diag_all, file.path(OUT_ROOT, "CSN_SCORE_PCA_diagnostics.csv"))
  message("CSN_SCORE PCA diagnostics saved: CSN_SCORE_PCA_diagnostics.csv")
}

if (length(all_vif_diag) > 0L) {
  vif_diag_all <- data.table::rbindlist(all_vif_diag, use.names = TRUE, fill = TRUE)
  data.table::fwrite(vif_diag_all, file.path(OUT_ROOT, "resid_collinearity_VIF_diagnostics.csv"))
  message("Collinearity VIF diagnostics saved: resid_collinearity_VIF_diagnostics.csv")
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
      "Parameters: eBayes(trend=TRUE, robust=TRUE) | FILTER_PROTEIN_CODING_ONLY=%s | MIN_LOG2_EXPR=%.1f | MIN_EXPR_PROP=%.2f | MIN_EXPR_MIN_SAMPLES=%d | MIN_SAMPLES_PER_PREDICTOR=%d | MIN_SAMPLES_PER_ARM=%d",
      FILTER_PROTEIN_CODING_ONLY, MIN_LOG2_EXPR, MIN_EXPR_PROP,
      MIN_EXPR_MIN_SAMPLES, MIN_SAMPLES_PER_PREDICTOR, MIN_SAMPLES_PER_ARM
    ),
    "",
    utils::capture.output(utils::sessionInfo())
  ),
  session_file
)

message("\n============================================================")
message("  All mRNA limma-trend DEG analyses completed!")
message(sprintf("  Output directory: %s", OUT_ROOT))
message("============================================================\n")
