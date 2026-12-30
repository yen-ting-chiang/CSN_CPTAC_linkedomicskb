################################################################################
# CSN Subunits SCNV Landscape and mRNA/Protein Dosage Correlation (CPTAC)
#
# Input : CPTAC GISTIC2 SCNV, WES MAF, RNA-seq fusion, mRNA, proteomics, and clinical metadata (10 cohorts).
# Method: Profile alteration frequencies, covariate-adjusted SCNV-expression correlations, and pan-cancer GISTIC2 dosage tests.
# Output: Alteration barplots, correlation bubble plots, dosage boxplots (TIFF/PDF), and summary CSV/XLSX tables.
################################################################################

# ==============================================================================
# Section 0: Package Verification and Loading
# ==============================================================================

required_cran <- c("data.table", "dplyr", "tidyr", "ggplot2", "scales", "openxlsx")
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

# Load Bioconductor annotation packages before dplyr/tidyr to avoid verb masking
suppressPackageStartupMessages({
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(scales)
  library(openxlsx)
  library(grid)
})

# ==============================================================================
# Section 1: Portable Path Resolution and Global Configuration
# ==============================================================================

#' Resolve project root directory portably across macOS, Windows, and Linux
resolve_base_path <- function() {
  is_project_root <- function(dir_path) {
    file.exists(file.path(dir_path, "BRCA", "BRCA_WES_CNV_gene_gistic_level.txt")) &&
      file.exists(file.path(dir_path, "BRCA", "BRCA_WES_CNV_gene_ratio_log2.txt")) &&
      file.exists(file.path(
        dir_path, "BRCA",
        "BRCA_RNAseq_gene_RSEM_coding_UQ_1500_log2_Tumor.txt"
      )) &&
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
    script_dir <- dirname(sub("^--file=", "", file_arg[1L]))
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
    "Could not locate CPTAC LinkedOmicsKB cohort directories relative to ",
    "current working directory (", getwd(), "). Please open ",
    "CSN_CPTAC_linkedomicskb.Rproj or setwd() to the project root before ",
    "running this script.",
    call. = FALSE
  )
}

BASE_DIR <- resolve_base_path()
OUT_ROOT <- file.path(BASE_DIR, "CSN_subunits_SCNV_alteration_and_expression_correlation")

DIR_CBIO_INDIV  <- file.path(OUT_ROOT, "01_cBioPortal_style_alteration_barplots", "individual")
DIR_CBIO_COMB   <- file.path(OUT_ROOT, "01_cBioPortal_style_alteration_barplots", "combined")
DIR_GISTIC_ALT  <- file.path(OUT_ROOT, "02_SCNV_GISTIC_proportion_barplots", "altered_SCNV_frequency")
DIR_GISTIC_COMP <- file.path(OUT_ROOT, "02_SCNV_GISTIC_proportion_barplots", "full_100pct_composition")
DIR_BUBBLE_ADJ  <- file.path(OUT_ROOT, "03_SCNV_expression_correlation_bubble_plots", "CovariateAdj")
DIR_BUBBLE_RAW  <- file.path(OUT_ROOT, "03_SCNV_expression_correlation_bubble_plots", "NoCovariate")
DIR_DOSAGE_IND  <- file.path(OUT_ROOT, "04_GISTIC_dosage_expression_boxplots", "individual")
DIR_DOSAGE_COMB <- file.path(OUT_ROOT, "04_GISTIC_dosage_expression_boxplots", "combined")
DIR_TABLES      <- file.path(OUT_ROOT, "tables")

invisible(lapply(
  c(
    OUT_ROOT, DIR_CBIO_INDIV, DIR_CBIO_COMB, DIR_GISTIC_ALT, DIR_GISTIC_COMP,
    DIR_BUBBLE_ADJ, DIR_BUBBLE_RAW, DIR_DOSAGE_IND, DIR_DOSAGE_COMB, DIR_TABLES
  ),
  dir.create,
  recursive    = TRUE,
  showWarnings = FALSE
))

# All 10 CPTAC cohorts in strict alphabetical order
DATASETS <- sort(c(
  "BRCA", "CCRCC", "COAD", "GBM", "HNSCC",
  "LSCC", "LUAD", "OV", "PDAC", "UCEC"
))

# 10 human COP9 signalosome (CSN) subunits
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

# ---- 1a. Analysis and Visualization Configuration ----------------------------

MIN_SAMPLES_CORR <- 10L    # min complete samples
MIN_GROUP_WILCOX <- 3L     # min samples per GISTIC2 group

# RNA-seq fusion filter (Arriba high-confidence intragenic calls)
INCLUDE_GENE_FUSIONS    <- TRUE
FUSION_CONFIDENCE_KEEP  <- c("high")
EXCLUDE_READTHROUGH_SV  <- TRUE

# BH FDR scope for bubble plots ("global", "per_subunit", or "per_dataset_modality")
FDR_SCOPE <- "global"

# Generate optional sensitivity / complementary outputs
GENERATE_UNADJUSTED_BUBBLE_PLOTS <- TRUE
GENERATE_GISTIC_DOSAGE_BOXPLOTS  <- TRUE

# Visual encoding parameters
OUT_DPI             <- 600L
HAS_RAGG            <- requireNamespace("ragg", quietly = TRUE)
FDR_SIG_CUTOFF      <- 0.05     # BH FDR threshold for thick black outline
STROKE_SIG          <- 1.65     # bold outline thickness for BH FDR < 0.05
STROKE_NONSIG       <- 0.40     # thin outline thickness for BH FDR >= 0.05
NEG_LOG10_FDR_CAP   <- 10       # -log10(FDR) size cap
BUBBLE_SIZE_RANGE   <- c(8.5, 15.0)  # bubble diameter range (mm)
BUBBLE_TEXT_SIZE    <- 2.55          # correlation label text size inside bubbles
R_WHITE_TEXT_CUTOFF <- 0.55          # |r| >= cutoff uses white text for contrast

COLOR_CORR_LOW  <- "#2166AC"    # deep blue (negative correlation)
COLOR_CORR_MID  <- "#FFFFFF"    # white (r = 0)
COLOR_CORR_HIGH <- "#B2182B"    # deep red (positive correlation)

# cBioPortal-style alteration palette and display order
CBIO_LEGEND_ORDER <- c(
  "Amplification",
  "Deep Deletion",
  "Mutation",
  "Structural Variant",
  "Multiple Alterations"
)
# Bottom-to-top bar stacking order matching cBioPortal cancer-type summaries
CBIO_STACK_ORDER <- c(
  "Multiple Alterations",
  "Structural Variant",
  "Deep Deletion",
  "Amplification",
  "Mutation"
)
CBIO_COLORS <- c(
  "Amplification"        = "#E31A1C",  # vivid red (GISTIC2 +2)
  "Deep Deletion"        = "#0033CC",  # deep blue (GISTIC2 -2)
  "Mutation"             = "#008000",  # vivid green (non-synonymous somatic)
  "Structural Variant"   = "#8A2BE2",  # purple (high-confidence gene fusion)
  "Multiple Alterations" = "#7F7F7F"   # grey (>= 2 alteration types)
)

# Full 5-tier GISTIC2 SCNV palette & ordering
GISTIC_FULL_LEVELS <- c(
  "Amplification (+2)",
  "Gain (+1)",
  "Diploid (0)",
  "Shallow Deletion (-1)",
  "Deep Deletion (-2)"
)
GISTIC_FULL_COLORS <- c(
  "Amplification (+2)"    = "#B2182B",
  "Gain (+1)"             = "#F4A582",
  "Diploid (0)"           = "#E5E5E5",
  "Shallow Deletion (-1)" = "#92C5DE",
  "Deep Deletion (-2)"    = "#2166AC"
)

# Non-diploid GISTIC2 alteration frequency palette
GISTIC_ALT_LEGEND_ORDER <- c(
  "Amplification (+2)",
  "Gain (+1)",
  "Shallow Deletion (-1)",
  "Deep Deletion (-2)",
  "Multiple CNV Types"
)
GISTIC_ALT_STACK_ORDER <- c(
  "Multiple CNV Types",
  "Deep Deletion (-2)",
  "Shallow Deletion (-1)",
  "Gain (+1)",
  "Amplification (+2)"
)
GISTIC_ALT_COLORS <- c(
  "Amplification (+2)"    = "#B2182B",
  "Gain (+1)"             = "#F4A582",
  "Shallow Deletion (-1)" = "#92C5DE",
  "Deep Deletion (-2)"    = "#2166AC",
  "Multiple CNV Types"    = "#7F7F7F"
)

# Correlation bubble plot x-axis modalities (left to right)
MODALITY_LEVELS <- c("SCNV vs RNA levels", "SCNV vs protein levels")
MODALITY_LABELS <- c(
  "SCNV vs RNA levels"     = "SCNV vs\nRNA levels",
  "SCNV vs protein levels" = "SCNV vs\nprotein levels"
)

# Validate required input files across all 10 CPTAC cohorts upfront
validate_cohort_files <- function(datasets = DATASETS, base_dir = BASE_DIR) {
  suffixes <- c(
    gistic = "_WES_CNV_gene_gistic_level.txt",
    ratio  = "_WES_CNV_gene_ratio_log2.txt",
    mut    = "_somatic_mutation.maf",
    fusion = "_RNAseq_gene_fusion_Tumor.txt",
    mrna   = "_RNAseq_gene_RSEM_coding_UQ_1500_log2_Tumor.txt",
    prot   = "_proteomics_gene_abundance_log2_reference_intensity_normalized_Tumor.txt",
    meta   = "_meta.txt",
    pheno  = "_phenotype.txt"
  )
  missing <- character(0)
  for (ds in datasets) {
    for (sfx in suffixes) {
      fp <- file.path(base_dir, ds, paste0(ds, sfx))
      if (!file.exists(fp)) {
        missing <- c(missing, fp)
      }
    }
  }
  if (length(missing) > 0L) {
    stop(
      "Missing required CPTAC LinkedOmicsKB input file(s):\n  ",
      paste(missing, collapse = "\n  "),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

validate_cohort_files()

message("======================================================================")
message("  CSN Subunits SCNV Alteration & Downstream Expression Correlation")
message("  Project root : ", BASE_DIR)
message("  Output dir   : ", OUT_ROOT)
message("  Cohorts      : ", paste(DATASETS, collapse = ", "))
message("  CSN subunits : ", paste(CSN_SUBUNITS, collapse = ", "))
message("  FDR scope    : ", FDR_SCOPE)
message("======================================================================\n")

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
ensembl_to_symbol <- setNames(names(symbol_to_ensembl), unname(symbol_to_ensembl))

message(sprintf("[Mapping] Verified %d / %d CSN subunits against canonical GRCh38 Ensembl IDs\n",
                length(symbol_to_ensembl), length(CSN_SUBUNITS)))

# ==============================================================================
# Section 3: Data Ingestion, Covariate Imputation, and Statistical Helpers
# ==============================================================================

#' Extract 10 x N numeric CSN subunit matrix from LinkedOmicsKB file
read_csn_matrix <- function(file_path,
                            sym2ens            = symbol_to_ensembl,
                            fill_missing_genes = NA_real_) {
  dt <- data.table::fread(
    file_path,
    header      = TRUE,
    check.names = FALSE,
    na.strings  = c("NA", "NaN", "nan", "")
  )
  idx_col    <- names(dt)[1L]
  sample_ids <- setdiff(names(dt), idx_col)
  ens_raw    <- as.character(dt[[idx_col]])
  ens_base   <- sub("\\.[0-9]+$", "", ens_raw)

  subunits <- names(sym2ens)
  out_mat  <- matrix(
    fill_missing_genes,
    nrow     = length(subunits),
    ncol     = length(sample_ids),
    dimnames = list(subunits, sample_ids)
  )

  for (sub in subunits) {
    target_ens <- unname(sym2ens[sub])
    hits <- which(ens_base == target_ens)
    if (length(hits) == 0L) next

    if (length(hits) == 1L) {
      chosen <- hits[1L]
    } else {
      # If multiple Ensembl version rows exist, retain the most complete row
      sub_block <- as.matrix(dt[hits, sample_ids, with = FALSE])
      storage.mode(sub_block) <- "double"
      n_fin <- rowSums(is.finite(sub_block))
      chosen <- hits[which.max(n_fin)]
    }

    vals <- suppressWarnings(as.numeric(unlist(dt[chosen, sample_ids, with = FALSE], use.names = FALSE)))
    vals[!is.finite(vals)] <- NA_real_
    out_mat[sub, ] <- vals
  }

  out_mat
}

#' Parse Arriba RNA-seq fusion file into 10 x N binary intragenic fusion matrix
read_csn_fusion_matrix <- function(file_path,
                                   sample_ids,
                                   ens2sym             = ensembl_to_symbol,
                                   subunits            = CSN_SUBUNITS,
                                   confidence_keep     = FUSION_CONFIDENCE_KEEP,
                                   exclude_readthrough = EXCLUDE_READTHROUGH_SV) {
  fus_mat <- matrix(
    0L,
    nrow     = length(subunits),
    ncol     = length(sample_ids),
    dimnames = list(subunits, sample_ids)
  )

  if (!file.exists(file_path)) {
    return(fus_mat)
  }

  raw_lines <- readLines(file_path, warn = FALSE)
  if (length(raw_lines) <= 1L) {
    return(fus_mat)
  }

  hdr <- strsplit(raw_lines[1L], "\t", fixed = TRUE)[[1L]]
  idx_sample <- which(hdr == "idx")[1L]
  idx_g1     <- which(hdr == "gene1")[1L]
  idx_g2     <- which(hdr == "gene2")[1L]
  idx_type   <- which(hdr == "type")[1L]
  idx_conf   <- which(hdr == "confidence")[1L]

  if (any(is.na(c(idx_sample, idx_g1, idx_g2)))) {
    warning(sprintf("Fusion file %s missing required columns (idx/gene1/gene2); skipping.",
                    basename(file_path)))
    return(fus_mat)
  }

  min_req_col <- max(c(idx_sample, idx_g1, idx_g2, idx_type, idx_conf), na.rm = TRUE)
  target_ens  <- names(ens2sym)

  # Extract intragenic base Ensembl IDs (exclude intergenic distance tags)
  extract_intragenic_ens <- function(field_str) {
    if (is.na(field_str) || !nzchar(field_str)) return(character(0))
    tokens <- trimws(strsplit(field_str, ",", fixed = TRUE)[[1L]])
    tokens <- tokens[!grepl("\\(", tokens)]
    if (length(tokens) == 0L) return(character(0))
    sub("\\.[0-9]+$", "", tokens)
  }

  for (ln in raw_lines[-1L]) {
    if (!nzchar(ln)) next
    parts <- strsplit(ln, "\t", fixed = TRUE)[[1L]]
    if (length(parts) < min_req_col) next

    sam <- trimws(parts[idx_sample])
    if (!(sam %in% sample_ids)) next

    # Filter by Arriba confidence tier if column present
    if (!is.na(idx_conf) && length(confidence_keep) > 0L) {
      conf_val <- tolower(trimws(parts[idx_conf]))
      if (!(conf_val %in% tolower(confidence_keep))) next
    }

    # Optionally exclude read-through transcription artifacts
    if (exclude_readthrough && !is.na(idx_type)) {
      type_val <- tolower(trimws(parts[idx_type]))
      if (grepl("read-through", type_val, fixed = TRUE)) next
    }

    cand_ens <- unique(c(
      extract_intragenic_ens(parts[idx_g1]),
      extract_intragenic_ens(parts[idx_g2])
    ))
    hit_ens <- intersect(cand_ens, target_ens)
    if (length(hit_ens) > 0L) {
      hit_syms <- unname(ens2sym[hit_ens])
      fus_mat[hit_syms, sam] <- 1L
    }
  }

  fus_mat
}

#' Parse cohort WES somatic MAF into binary CSN subunit mutation matrix
read_csn_maf_matrix <- function(file_path, subunits = CSN_SUBUNITS) {
  qual_vc <- c(
    "Missense_Mutation", "Nonsense_Mutation", "Splice_Site",
    "Translation_Start_Site", "Nonstop_Mutation",
    "Frame_Shift_Del", "Frame_Shift_Ins", "In_Frame_Del", "In_Frame_Ins"
  )

  maf_dt <- data.table::fread(
    file_path,
    sep        = "\t",
    header     = TRUE,
    select     = c("Hugo_Symbol", "Tumor_Sample_Barcode",
                   "Variant_Classification", "ExonicFunc.refGene"),
    data.table = FALSE
  )

  all_samples <- unique(as.character(maf_dt$Tumor_Sample_Barcode))
  mut_mat <- matrix(
    0L,
    nrow     = length(subunits),
    ncol     = length(all_samples),
    dimnames = list(subunits, all_samples)
  )

  csn_rows <- maf_dt[maf_dt$Hugo_Symbol %in% subunits, , drop = FALSE]
  if (nrow(csn_rows) == 0L) return(mut_mat)

  vc <- trimws(as.character(csn_rows$Variant_Classification))
  vc[is.na(vc) | vc %in% c("", ".", "NA")] <- NA_character_
  ef <- tolower(trimws(as.character(csn_rows$ExonicFunc.refGene)))
  ef[is.na(ef) | ef %in% c("", ".", "na")] <- NA_character_

  is_qual <- (!is.na(vc) & (vc %in% qual_vc)) |
    (!is.na(vc) & (vc == "Unknown") & !is.na(ef) & (ef != "synonymous snv"))

  qual_rows <- csn_rows[is_qual, , drop = FALSE]
  if (nrow(qual_rows) > 0L) {
    for (ri in seq_len(nrow(qual_rows))) {
      g <- as.character(qual_rows$Hugo_Symbol[ri])
      s <- as.character(qual_rows$Tumor_Sample_Barcode[ri])
      if (g %in% subunits && s %in% all_samples) {
        mut_mat[g, s] <- 1L
      }
    }
  }

  mut_mat
}

#' Load and impute clinical covariates (Sex: mode; Age/WES_purity: median)
load_and_impute_covariates <- function(ds_id, sample_ids, base_dir = BASE_DIR) {
  ds_dir <- file.path(base_dir, ds_id)

  meta_dt <- data.table::fread(
    file.path(ds_dir, paste0(ds_id, "_meta.txt")),
    header      = TRUE,
    check.names = FALSE
  )
  if (nrow(meta_dt) > 0L && as.character(meta_dt[[1L]][1L]) == "data_type") {
    meta_dt <- meta_dt[-1L, ]
  }
  meta_df <- as.data.frame(meta_dt, check.names = FALSE, stringsAsFactors = FALSE)
  rownames(meta_df) <- as.character(meta_df[[1L]])

  pheno_dt <- data.table::fread(
    file.path(ds_dir, paste0(ds_id, "_phenotype.txt")),
    header      = TRUE,
    check.names = FALSE
  )
  pheno_df <- as.data.frame(pheno_dt, check.names = FALSE, stringsAsFactors = FALSE)
  rownames(pheno_df) <- as.character(pheno_df[[1L]])

  cov_df <- data.frame(row.names = sample_ids, check.names = FALSE)

  # 1. Sex (Female = 0, Male = 1)
  if ("Sex" %in% names(meta_df)) {
    sex_raw <- trimws(tolower(as.character(meta_df[sample_ids, "Sex"])))
    sex_num <- rep(NA_real_, length(sample_ids))
    sex_num[sex_raw == "female"] <- 0
    sex_num[sex_raw == "male"]   <- 1
    cov_df$sex <- sex_num
  } else {
    cov_df$sex <- NA_real_
  }

  # 2. Age
  if ("Age" %in% names(meta_df)) {
    cov_df$age <- suppressWarnings(as.numeric(meta_df[sample_ids, "Age"]))
  } else {
    cov_df$age <- NA_real_
  }

  # 3. Tumor Purity (WES_purity)
  if ("WES_purity" %in% names(pheno_df)) {
    cov_df$purity <- suppressWarnings(as.numeric(pheno_df[sample_ids, "WES_purity"]))
  } else {
    cov_df$purity <- NA_real_
  }

  n_total  <- nrow(cov_df)
  log_rows <- list()

  # Impute Sex (mode)
  n_miss_sex <- sum(is.na(cov_df$sex))
  if (n_miss_sex > 0L && n_miss_sex < n_total) {
    tbl      <- sort(table(cov_df$sex[!is.na(cov_df$sex)]), decreasing = TRUE)
    mode_num <- as.numeric(names(tbl)[1L])
    mode_lbl <- ifelse(mode_num == 0, "Female (0)", "Male (1)")
    cov_df$sex[is.na(cov_df$sex)] <- mode_num
    sex_msg <- sprintf("Imputed %d / %d missing Sex values with mode = %s",
                       n_miss_sex, n_total, mode_lbl)
    sex_imp <- mode_num
    sex_mth <- "mode"
  } else if (n_miss_sex == n_total) {
    sex_msg <- "All Sex values missing; column dropped"
    sex_imp <- NA_real_
    sex_mth <- "dropped_all_missing"
  } else {
    sex_msg <- sprintf("No missing Sex values (%d samples)", n_total)
    sex_imp <- NA_real_
    sex_mth <- "none"
  }
  log_rows[["sex"]] <- data.frame(
    dataset = ds_id, covariate = "sex", n_total = n_total, n_missing = n_miss_sex,
    pct_missing = round(100 * n_miss_sex / max(1L, n_total), 2),
    imputation_method = sex_mth, imputed_value = sex_imp, result = sex_msg,
    stringsAsFactors = FALSE
  )

  # Impute Age (median)
  n_miss_age <- sum(is.na(cov_df$age))
  if (n_miss_age > 0L && n_miss_age < n_total) {
    med_age <- stats::median(cov_df$age, na.rm = TRUE)
    cov_df$age[is.na(cov_df$age)] <- med_age
    age_msg <- sprintf("Imputed %d / %d missing Age values with median = %.1f",
                       n_miss_age, n_total, med_age)
    age_imp <- round(med_age, 4)
    age_mth <- "median"
  } else if (n_miss_age == n_total) {
    age_msg <- "All Age values missing; column dropped"
    age_imp <- NA_real_
    age_mth <- "dropped_all_missing"
  } else {
    age_msg <- sprintf("No missing Age values (%d samples)", n_total)
    age_imp <- NA_real_
    age_mth <- "none"
  }
  log_rows[["age"]] <- data.frame(
    dataset = ds_id, covariate = "age", n_total = n_total, n_missing = n_miss_age,
    pct_missing = round(100 * n_miss_age / max(1L, n_total), 2),
    imputation_method = age_mth, imputed_value = age_imp, result = age_msg,
    stringsAsFactors = FALSE
  )

  # Impute WES_purity (median)
  n_miss_pur <- sum(is.na(cov_df$purity))
  if (n_miss_pur > 0L && n_miss_pur < n_total) {
    med_pur <- stats::median(cov_df$purity, na.rm = TRUE)
    cov_df$purity[is.na(cov_df$purity)] <- med_pur
    pur_msg <- sprintf("Imputed %d / %d missing WES_purity values with median = %.4f",
                       n_miss_pur, n_total, med_pur)
    pur_imp <- round(med_pur, 4)
    pur_mth <- "median"
  } else if (n_miss_pur == n_total) {
    pur_msg <- "All WES_purity values missing; column dropped"
    pur_imp <- NA_real_
    pur_mth <- "dropped_all_missing"
  } else {
    pur_msg <- sprintf("No missing WES_purity values (%d samples)", n_total)
    pur_imp <- NA_real_
    pur_mth <- "none"
  }
  log_rows[["purity"]] <- data.frame(
    dataset = ds_id, covariate = "purity", n_total = n_total, n_missing = n_miss_pur,
    pct_missing = round(100 * n_miss_pur / max(1L, n_total), 2),
    imputation_method = pur_mth, imputed_value = pur_imp, result = pur_msg,
    stringsAsFactors = FALSE
  )

  # Drop all-NA or zero-variance covariates (e.g., Sex in BRCA, OV, UCEC)
  drop_cols <- character(0)
  for (cn in names(cov_df)) {
    vals <- cov_df[[cn]]
    fin  <- vals[is.finite(vals)]
    if (length(fin) == 0L || length(unique(fin)) <= 1L) {
      drop_cols <- c(drop_cols, cn)
    }
  }
  cov_use <- if (length(drop_cols) > 0L) {
    cov_df[, setdiff(names(cov_df), drop_cols), drop = FALSE]
  } else {
    cov_df
  }

  imp_table <- do.call(rbind, log_rows)
  rownames(imp_table) <- NULL
  imp_table$retained_in_model <- !(imp_table$covariate %in% drop_cols)

  list(
    cov_df           = cov_use,
    dropped_cols     = drop_cols,
    imputation_table = imp_table
  )
}

#' Exact FWL partial Pearson correlation and rank-based partial Spearman sensitivity
partial_cor_test <- function(x, y, cov_mat = NULL, min_n = MIN_SAMPLES_CORR) {
  empty_res <- function(n_val = 0L) {
    list(
      pearson_r      = NA_real_,
      r_ci_lower     = NA_real_,
      r_ci_upper     = NA_real_,
      t_statistic    = NA_real_,
      p_value        = NA_real_,
      spearman_rho   = NA_real_,
      spearman_t     = NA_real_,
      spearman_p     = NA_real_,
      n_samples      = as.integer(n_val),
      n_covariates   = NA_integer_,
      df             = NA_integer_,
      cov_used       = NA_character_
    )
  }

  ok <- is.finite(x) & is.finite(y)
  if (!is.null(cov_mat) && ncol(cov_mat) > 0L) {
    ok_cov <- apply(cov_mat, 1L, function(row) all(is.finite(row)))
    ok <- ok & ok_cov
  }
  n <- as.integer(sum(ok))
  if (n < min_n) return(empty_res(n))

  x_use <- as.numeric(x[ok])
  y_use <- as.numeric(y[ok])

  sd_x <- stats::sd(x_use)
  sd_y <- stats::sd(y_use)
  if (!is.finite(sd_x) || sd_x == 0 || !is.finite(sd_y) || sd_y == 0) {
    return(empty_res(n))
  }

  # Retain only non-constant covariates on this exact complete-case subset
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

  # --- Primary: Exact (partial) Pearson correlation ---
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
  if (df < 1L) return(empty_res(n))

  sd_rx <- stats::sd(rx)
  sd_ry <- stats::sd(ry)
  if (!is.finite(sd_rx) || sd_rx <= tol * sd_x ||
      !is.finite(sd_ry) || sd_ry <= tol * sd_y) {
    return(empty_res(n))
  }

  r <- suppressWarnings(stats::cor(rx, ry, method = "pearson"))
  if (!is.finite(r)) return(empty_res(n))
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

  # --- Sensitivity: Rank-based (partial) Spearman correlation ---
  sp_rho <- NA_real_
  sp_t   <- NA_real_
  sp_p   <- NA_real_

  x_rk   <- rank(x_use, ties.method = "average")
  y_rk   <- rank(y_use, ties.method = "average")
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

    df_sp    <- as.integer(n - 2L - k_sp)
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
    pearson_r    = r,
    r_ci_lower   = ci_lo,
    r_ci_upper   = ci_hi,
    t_statistic  = t_stat,
    p_value      = p_val,
    spearman_rho = sp_rho,
    spearman_t   = sp_t,
    spearman_p   = sp_p,
    n_samples    = n,
    n_covariates = k,
    df           = df,
    cov_used     = cov_used_str
  )
}

#' Format p-value cleanly for plot annotations
format_pval <- function(p) {
  if (!is.finite(p)) return("NA")
  if (p < 1e-16) return("< 1e-16")
  if (p < 0.001) return(sprintf("%.2e", p))
  sprintf("%.3f", p)
}

#' Open portable high-resolution TIFF device
open_tiff_device <- function(filename, width, height, dpi = OUT_DPI) {
  if (HAS_RAGG) {
    ragg::agg_tiff(
      filename    = filename,
      width       = width,
      height      = height,
      units       = "in",
      res         = dpi,
      compression = "lzw",
      background  = "white"
    )
  } else if (identical(Sys.info()[["sysname"]], "Darwin")) {
    # Fall back to uncompressed TIFF on macOS Quartz
    grDevices::tiff(
      filename = filename,
      width    = width,
      height   = height,
      units    = "in",
      res      = dpi,
      bg       = "white"
    )
  } else {
    grDevices::tiff(
      filename    = filename,
      width       = width,
      height      = height,
      units       = "in",
      res         = dpi,
      compression = "lzw",
      bg          = "white"
    )
  }
}

#' Save ggplot as 600 DPI TIFF and vector PDF
save_plot_pair <- function(plot_obj, out_base, width, height, dpi = OUT_DPI) {
  tiff_file <- paste0(out_base, ".tiff")
  pdf_file  <- paste0(out_base, ".pdf")

  open_tiff_device(filename = tiff_file, width = width, height = height, dpi = dpi)
  tryCatch(invisible(print(plot_obj)), finally = grDevices::dev.off())

  ggplot2::ggsave(
    filename  = pdf_file,
    plot      = plot_obj,
    width     = width,
    height    = height,
    units     = "in",
    bg        = "white",
    limitsize = FALSE
  )
  invisible(list(tiff = tiff_file, pdf = pdf_file))
}

#' Arrange ggplot list onto aligned grid using base grid
save_grid_multipanel <- function(plot_list,
                                 out_base,
                                 nrow,
                                 ncol,
                                 width,
                                 height,
                                 dpi = OUT_DPI) {
  grobs <- lapply(plot_list, ggplot2::ggplotGrob)
  # Align column widths across grobs
  n_cols_each <- vapply(grobs, function(g) length(g$widths), integer(1))
  if (length(grobs) > 1L && length(unique(n_cols_each)) == 1L) {
    max_widths <- do.call(grid::unit.pmax, lapply(grobs, function(g) g$widths))
    grobs <- lapply(grobs, function(g) {
      g$widths <- max_widths
      g
    })
  }

  draw_grid <- function() {
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(
      layout = grid::grid.layout(nrow = nrow, ncol = ncol)
    ))
    for (i in seq_along(grobs)) {
      r_idx <- ((i - 1L) %/% ncol) + 1L
      c_idx <- ((i - 1L) %% ncol) + 1L
      grid::pushViewport(grid::viewport(layout.pos.row = r_idx, layout.pos.col = c_idx))
      grid::grid.draw(grobs[[i]])
      grid::popViewport()
    }
    grid::popViewport()
  }

  tiff_file <- paste0(out_base, ".tiff")
  pdf_file  <- paste0(out_base, ".pdf")

  open_tiff_device(filename = tiff_file, width = width, height = height, dpi = dpi)
  tryCatch(draw_grid(), finally = grDevices::dev.off())

  grDevices::pdf(
    file   = pdf_file,
    width  = width,
    height = height,
    bg     = "white"
  )
  tryCatch(draw_grid(), finally = grDevices::dev.off())

  invisible(list(tiff = tiff_file, pdf = pdf_file))
}

# ==============================================================================
# Section 4: Per-Cohort Alteration Profiling and Correlation Analysis
# ==============================================================================

cbio_summary_list   <- list()
gistic_summary_list <- list()
corr_records_list   <- list()
dosage_long_list    <- list()
cov_imp_log_list    <- list()

for (ds in DATASETS) {
  message(sprintf("========== Processing cohort: %s ==========", ds))
  ds_dir <- file.path(BASE_DIR, ds)

  # --- 4a. Read CSN matrices across omics layers ----------------------------
  gistic_mat <- read_csn_matrix(
    file.path(ds_dir, paste0(ds, "_WES_CNV_gene_gistic_level.txt")),
    fill_missing_genes = NA_real_
  )
  ratio_mat <- read_csn_matrix(
    file.path(ds_dir, paste0(ds, "_WES_CNV_gene_ratio_log2.txt")),
    fill_missing_genes = NA_real_
  )
  mut_mat <- read_csn_maf_matrix(
    file.path(ds_dir, paste0(ds, "_somatic_mutation.maf")),
    subunits = CSN_SUBUNITS
  )
  mrna_mat <- read_csn_matrix(
    file.path(ds_dir, paste0(ds, "_RNAseq_gene_RSEM_coding_UQ_1500_log2_Tumor.txt")),
    fill_missing_genes = NA_real_
  )
  prot_mat <- read_csn_matrix(
    file.path(ds_dir, paste0(ds, "_proteomics_gene_abundance_log2_reference_intensity_normalized_Tumor.txt")),
    fill_missing_genes = NA_real_
  )

  cnv_samples  <- colnames(gistic_mat)
  mut_samples  <- colnames(mut_mat)
  mrna_samples <- colnames(mrna_mat)
  prot_samples <- colnames(prot_mat)

  # Tumors profiled by both WES CNV and WES somatic mutation
  cbio_samples <- intersect(cnv_samples, mut_samples)

  # Parse qualifying intragenic RNA-seq gene fusions on cbio_samples
  if (INCLUDE_GENE_FUSIONS) {
    fusion_mat <- read_csn_fusion_matrix(
      file_path  = file.path(ds_dir, paste0(ds, "_RNAseq_gene_fusion_Tumor.txt")),
      sample_ids = cbio_samples
    )
  } else {
    fusion_mat <- matrix(
      0L,
      nrow     = length(CSN_SUBUNITS),
      ncol     = length(cbio_samples),
      dimnames = list(CSN_SUBUNITS, cbio_samples)
    )
  }

  sam_cnv_mrna <- intersect(colnames(ratio_mat), mrna_samples)
  sam_cnv_prot <- intersect(colnames(ratio_mat), prot_samples)

  message(sprintf(
    "  [%s] Tumors: GISTIC/CNV=%d | WES CNV+Mut=%d | CNV+mRNA=%d | CNV+Prot=%d | High-conf CSN fusions=%d",
    ds, length(cnv_samples), length(cbio_samples),
    length(sam_cnv_mrna), length(sam_cnv_prot), sum(fusion_mat > 0L)
  ))

  # --- 4b. Load and impute covariates (Sex, Age, WES_purity) ----------------
  cov_res <- load_and_impute_covariates(ds_id = ds, sample_ids = colnames(ratio_mat))
  cov_df  <- cov_res$cov_df
  cov_imp_log_list[[ds]] <- cov_res$imputation_table

  message(sprintf(
    "  [%s] Retained covariates: %s%s",
    ds,
    if (ncol(cov_df) > 0L) paste(names(cov_df), collapse = ", ") else "(none)",
    if (length(cov_res$dropped_cols) > 0L) {
      sprintf(" (dropped constant/all-NA: %s)", paste(cov_res$dropped_cols, collapse = ", "))
    } else {
      ""
    }
  ))

  # --- 4c. Part 1A: Multi-alteration profiling ------------------------------
  classify_cbio_sample_status <- function(amp_flag, del_flag, mut_flag, sv_flag) {
    n_types <- as.integer(amp_flag) + as.integer(del_flag) +
      as.integer(mut_flag) + as.integer(sv_flag)
    status <- rep("Unaltered", length(n_types))
    status[n_types >= 2L] <- "Multiple Alterations"
    status[n_types == 1L & amp_flag] <- "Amplification"
    status[n_types == 1L & del_flag] <- "Deep Deletion"
    status[n_types == 1L & mut_flag] <- "Mutation"
    status[n_types == 1L & sv_flag]  <- "Structural Variant"
    status
  }

  g_cbio <- gistic_mat[, cbio_samples, drop = FALSE]
  m_cbio <- mut_mat[, cbio_samples, drop = FALSE]
  f_cbio <- fusion_mat[, cbio_samples, drop = FALSE]
  n_cbio <- length(cbio_samples)

  # Union across all 10 CSN subunits ("All CSN subunits")
  all_amp <- colSums(g_cbio == 2,  na.rm = TRUE) > 0L
  all_del <- colSums(g_cbio == -2, na.rm = TRUE) > 0L
  all_mut <- colSums(m_cbio == 1,  na.rm = TRUE) > 0L
  all_sv  <- colSums(f_cbio == 1L, na.rm = TRUE) > 0L
  all_stat <- classify_cbio_sample_status(all_amp, all_del, all_mut, all_sv)

  cbio_targets <- c("All CSN subunits", CSN_SUBUNITS)
  for (tgt in cbio_targets) {
    if (tgt == "All CSN subunits") {
      st_vec <- all_stat
    } else {
      st_vec <- classify_cbio_sample_status(
        amp_flag = !is.na(g_cbio[tgt, ]) & (g_cbio[tgt, ] == 2),
        del_flag = !is.na(g_cbio[tgt, ]) & (g_cbio[tgt, ] == -2),
        mut_flag = !is.na(m_cbio[tgt, ]) & (m_cbio[tgt, ] == 1),
        sv_flag  = !is.na(f_cbio[tgt, ]) & (f_cbio[tgt, ] == 1L)
      )
    }

    cnt_amp  <- sum(st_vec == "Amplification")
    cnt_del  <- sum(st_vec == "Deep Deletion")
    cnt_mut  <- sum(st_vec == "Mutation")
    cnt_sv   <- sum(st_vec == "Structural Variant")
    cnt_mult <- sum(st_vec == "Multiple Alterations")
    cnt_unalt <- sum(st_vec == "Unaltered")
    cnt_alt  <- n_cbio - cnt_unalt

    cbio_summary_list[[paste(ds, tgt, sep = "|")]] <- data.frame(
      dataset                   = ds,
      target                    = tgt,
      n_samples                 = as.integer(n_cbio),
      n_altered                 = as.integer(cnt_alt),
      pct_altered               = 100 * cnt_alt / n_cbio,
      n_amplification           = as.integer(cnt_amp),
      pct_amplification         = 100 * cnt_amp / n_cbio,
      n_deep_deletion           = as.integer(cnt_del),
      pct_deep_deletion         = 100 * cnt_del / n_cbio,
      n_mutation                = as.integer(cnt_mut),
      pct_mutation              = 100 * cnt_mut / n_cbio,
      n_structural_variant      = as.integer(cnt_sv),
      pct_structural_variant    = 100 * cnt_sv / n_cbio,
      n_multiple_alterations    = as.integer(cnt_mult),
      pct_multiple_alterations  = 100 * cnt_mult / n_cbio,
      n_unaltered               = as.integer(cnt_unalt),
      pct_unaltered             = 100 * cnt_unalt / n_cbio,
      stringsAsFactors          = FALSE
    )
  }

  # --- 4d. Part 1B: Full 5-tier GISTIC2 SCNV proportion profiling -----------
  n_gistic_all <- length(cnv_samples)

  # Pan-subunit union ("All CSN subunits") for non-diploid GISTIC2 classes
  any_amp2  <- colSums(gistic_mat == 2,  na.rm = TRUE) > 0L
  any_gain1 <- colSums(gistic_mat == 1,  na.rm = TRUE) > 0L
  any_sdel1 <- colSums(gistic_mat == -1, na.rm = TRUE) > 0L
  any_ddel2 <- colSums(gistic_mat == -2, na.rm = TRUE) > 0L
  n_cnv_cls <- as.integer(any_amp2) + as.integer(any_gain1) +
    as.integer(any_sdel1) + as.integer(any_ddel2)

  all_cnv_status <- rep("Diploid (0)", n_gistic_all)
  all_cnv_status[n_cnv_cls >= 2L] <- "Multiple CNV Types"
  all_cnv_status[n_cnv_cls == 1L & any_amp2]  <- "Amplification (+2)"
  all_cnv_status[n_cnv_cls == 1L & any_gain1] <- "Gain (+1)"
  all_cnv_status[n_cnv_cls == 1L & any_sdel1] <- "Shallow Deletion (-1)"
  all_cnv_status[n_cnv_cls == 1L & any_ddel2] <- "Deep Deletion (-2)"

  gistic_summary_list[[paste(ds, "All CSN subunits", sep = "|")]] <- data.frame(
    dataset                 = ds,
    target                  = "All CSN subunits",
    n_samples               = as.integer(n_gistic_all),
    n_deep_deletion         = as.integer(sum(all_cnv_status == "Deep Deletion (-2)")),
    pct_deep_deletion       = 100 * sum(all_cnv_status == "Deep Deletion (-2)") / n_gistic_all,
    n_shallow_deletion      = as.integer(sum(all_cnv_status == "Shallow Deletion (-1)")),
    pct_shallow_deletion    = 100 * sum(all_cnv_status == "Shallow Deletion (-1)") / n_gistic_all,
    n_diploid               = as.integer(sum(all_cnv_status == "Diploid (0)")),
    pct_diploid             = 100 * sum(all_cnv_status == "Diploid (0)") / n_gistic_all,
    n_gain                  = as.integer(sum(all_cnv_status == "Gain (+1)")),
    pct_gain                = 100 * sum(all_cnv_status == "Gain (+1)") / n_gistic_all,
    n_amplification         = as.integer(sum(all_cnv_status == "Amplification (+2)")),
    pct_amplification       = 100 * sum(all_cnv_status == "Amplification (+2)") / n_gistic_all,
    n_multiple_cnv_types    = as.integer(sum(all_cnv_status == "Multiple CNV Types")),
    pct_multiple_cnv_types  = 100 * sum(all_cnv_status == "Multiple CNV Types") / n_gistic_all,
    n_any_scnv              = as.integer(sum(all_cnv_status != "Diploid (0)")),
    pct_any_scnv            = 100 * sum(all_cnv_status != "Diploid (0)") / n_gistic_all,
    pct_any_gain_or_amp     = 100 * sum(any_amp2 | any_gain1) / n_gistic_all,
    pct_any_loss_or_del     = 100 * sum(any_ddel2 | any_sdel1) / n_gistic_all,
    stringsAsFactors        = FALSE
  )

  # Per-subunit 5-tier GISTIC2 counts and proportions
  for (sub in CSN_SUBUNITS) {
    gv <- gistic_mat[sub, ]
    ok_g <- is.finite(gv)
    n_g  <- sum(ok_g)
    if (n_g == 0L) next
    gv_ok <- gv[ok_g]

    n_m2 <- sum(gv_ok == -2)
    n_m1 <- sum(gv_ok == -1)
    n_0  <- sum(gv_ok == 0)
    n_p1 <- sum(gv_ok == 1)
    n_p2 <- sum(gv_ok == 2)
    n_alt_g <- n_m2 + n_m1 + n_p1 + n_p2

    gistic_summary_list[[paste(ds, sub, sep = "|")]] <- data.frame(
      dataset                 = ds,
      target                  = sub,
      n_samples               = as.integer(n_g),
      n_deep_deletion         = as.integer(n_m2),
      pct_deep_deletion       = 100 * n_m2 / n_g,
      n_shallow_deletion      = as.integer(n_m1),
      pct_shallow_deletion    = 100 * n_m1 / n_g,
      n_diploid               = as.integer(n_0),
      pct_diploid             = 100 * n_0 / n_g,
      n_gain                  = as.integer(n_p1),
      pct_gain                = 100 * n_p1 / n_g,
      n_amplification         = as.integer(n_p2),
      pct_amplification       = 100 * n_p2 / n_g,
      n_multiple_cnv_types    = 0L,
      pct_multiple_cnv_types  = 0,
      n_any_scnv              = as.integer(n_alt_g),
      pct_any_scnv            = 100 * n_alt_g / n_g,
      pct_any_gain_or_amp     = 100 * (n_p1 + n_p2) / n_g,
      pct_any_loss_or_del     = 100 * (n_m2 + n_m1) / n_g,
      stringsAsFactors        = FALSE
    )
  }

  # --- 4e. Part 2: SCNV vs mRNA & SCNV vs Protein Correlations --------------
  cov_mat_mrna <- if (ncol(cov_df) > 0L) {
    as.matrix(cov_df[sam_cnv_mrna, , drop = FALSE])
  } else {
    NULL
  }
  cov_mat_prot <- if (ncol(cov_df) > 0L) {
    as.matrix(cov_df[sam_cnv_prot, , drop = FALSE])
  } else {
    NULL
  }

  modality_specs <- list(
    list(
      modality = "SCNV vs RNA levels",
      samples  = sam_cnv_mrna,
      expr_mat = mrna_mat,
      cov_mat  = cov_mat_mrna
    ),
    list(
      modality = "SCNV vs protein levels",
      samples  = sam_cnv_prot,
      expr_mat = prot_mat,
      cov_mat  = cov_mat_prot
    )
  )

  for (sub in CSN_SUBUNITS) {
    for (ms in modality_specs) {
      sams <- ms$samples
      x_scnv <- as.numeric(ratio_mat[sub, sams])
      y_expr <- as.numeric(ms$expr_mat[sub, sams])

      for (ver in c("CovariateAdj", "NoCovariate")) {
        cmat <- if (ver == "CovariateAdj") ms$cov_mat else NULL
        res  <- partial_cor_test(x = x_scnv, y = y_expr, cov_mat = cmat, min_n = MIN_SAMPLES_CORR)

        key <- paste(ds, sub, ms$modality, ver, sep = "|")
        corr_records_list[[key]] <- data.frame(
          dataset      = ds,
          subunit      = sub,
          ensembl_id   = unname(symbol_to_ensembl[sub]),
          modality     = ms$modality,
          version      = ver,
          n_samples    = res$n_samples,
          n_covariates = res$n_covariates,
          df           = res$df,
          cov_used     = res$cov_used,
          pearson_r    = res$pearson_r,
          r_ci_lower   = res$r_ci_lower,
          r_ci_upper   = res$r_ci_upper,
          t_statistic  = res$t_statistic,
          p_value      = res$p_value,
          spearman_rho = res$spearman_rho,
          spearman_t   = res$spearman_t,
          spearman_p   = res$spearman_p,
          stringsAsFactors = FALSE
        )
      }
    }

    # --- 4f. Collect z-scored expression for GISTIC2 boxplots (n >= 10) -----
    z_vec <- function(v) {
      fin <- is.finite(v)
      if (sum(fin) < MIN_SAMPLES_CORR) return(rep(NA_real_, length(v)))
      sdv <- stats::sd(v[fin])
      if (!is.finite(sdv) || sdv == 0) return(rep(NA_real_, length(v)))
      (v - mean(v[fin])) / sdv
    }

    mrna_z <- z_vec(as.numeric(mrna_mat[sub, sam_cnv_mrna]))
    dosage_long_list[[paste(ds, sub, "RNA", sep = "|")]] <- data.frame(
      dataset     = ds,
      subunit     = sub,
      sample_id   = sam_cnv_mrna,
      modality    = "RNA level",
      gistic_num  = as.integer(gistic_mat[sub, sam_cnv_mrna]),
      scnv_log2   = as.numeric(ratio_mat[sub, sam_cnv_mrna]),
      expr_raw    = as.numeric(mrna_mat[sub, sam_cnv_mrna]),
      expr_zscore = mrna_z,
      stringsAsFactors = FALSE
    )

    prot_z <- z_vec(as.numeric(prot_mat[sub, sam_cnv_prot]))
    dosage_long_list[[paste(ds, sub, "Protein", sep = "|")]] <- data.frame(
      dataset     = ds,
      subunit     = sub,
      sample_id   = sam_cnv_prot,
      modality    = "Protein level",
      gistic_num  = as.integer(gistic_mat[sub, sam_cnv_prot]),
      scnv_log2   = as.numeric(ratio_mat[sub, sam_cnv_prot]),
      expr_raw    = as.numeric(prot_mat[sub, sam_cnv_prot]),
      expr_zscore = prot_z,
      stringsAsFactors = FALSE
    )
  }
}

# Combine master result tables
cbio_summary_df   <- as.data.frame(data.table::rbindlist(cbio_summary_list, use.names = TRUE))
gistic_summary_df <- as.data.frame(data.table::rbindlist(gistic_summary_list, use.names = TRUE))
corr_df           <- as.data.frame(data.table::rbindlist(corr_records_list, use.names = TRUE))
dosage_long_df    <- as.data.frame(data.table::rbindlist(dosage_long_list, use.names = TRUE))
cov_imp_log_df    <- as.data.frame(data.table::rbindlist(cov_imp_log_list, use.names = TRUE))

# ==============================================================================
# Section 5: Multiplicity Adjustment (BH FDR) and Pan-Cancer Summaries
# ==============================================================================

message("\n[Stats] Applying Benjamini-Hochberg (BH) FDR adjustment ...")

corr_df$BH_FDR_global               <- NA_real_
corr_df$BH_FDR_per_subunit          <- NA_real_
corr_df$BH_FDR_per_dataset_modality <- NA_real_
corr_df$spearman_BH_FDR_global      <- NA_real_

for (ver in unique(corr_df$version)) {
  # 1. Global BH FDR across all evaluable (dataset x subunit x modality) tests
  idx_v <- which(corr_df$version == ver & is.finite(corr_df$p_value))
  if (length(idx_v) > 0L) {
    corr_df$BH_FDR_global[idx_v] <- stats::p.adjust(corr_df$p_value[idx_v], method = "BH")
  }
  idx_sp <- which(corr_df$version == ver & is.finite(corr_df$spearman_p))
  if (length(idx_sp) > 0L) {
    corr_df$spearman_BH_FDR_global[idx_sp] <- stats::p.adjust(corr_df$spearman_p[idx_sp], method = "BH")
  }

  # 2. Per-subunit BH FDR (across 10 datasets x 2 modalities)
  for (sub in CSN_SUBUNITS) {
    idx_s <- which(corr_df$version == ver & corr_df$subunit == sub & is.finite(corr_df$p_value))
    if (length(idx_s) > 0L) {
      corr_df$BH_FDR_per_subunit[idx_s] <- stats::p.adjust(corr_df$p_value[idx_s], method = "BH")
    }
  }

  # 3. Per-(dataset, modality) BH FDR (across 10 CSN subunits)
  for (ds in DATASETS) {
    for (mod in MODALITY_LEVELS) {
      idx_dm <- which(
        corr_df$version == ver & corr_df$dataset == ds &
          corr_df$modality == mod & is.finite(corr_df$p_value)
      )
      if (length(idx_dm) > 0L) {
        corr_df$BH_FDR_per_dataset_modality[idx_dm] <- stats::p.adjust(
          corr_df$p_value[idx_dm], method = "BH"
        )
      }
    }
  }
}

# Assign primary BH_FDR column according to FDR_SCOPE
corr_df$BH_FDR <- switch(
  FDR_SCOPE,
  "global"               = corr_df$BH_FDR_global,
  "per_subunit"          = corr_df$BH_FDR_per_subunit,
  "per_dataset_modality" = corr_df$BH_FDR_per_dataset_modality,
  stop("Invalid FDR_SCOPE: '", FDR_SCOPE, "'. Use 'global', 'per_subunit', or 'per_dataset_modality'.")
)

corr_df$neg_log10_fdr <- ifelse(
  is.finite(corr_df$BH_FDR),
  -log10(pmin(pmax(corr_df$BH_FDR, .Machine$double.xmin), 1)),
  NA_real_
)
corr_df$is_sig_fdr05 <- is.finite(corr_df$BH_FDR) & (corr_df$BH_FDR < FDR_SIG_CUTOFF)

# Flag high-diploid cohorts (>= 85% diploid)
gistic_dip_map <- gistic_summary_df[
  gistic_summary_df$target %in% CSN_SUBUNITS,
  c("dataset", "target", "pct_diploid"),
  drop = FALSE
]
names(gistic_dip_map)[names(gistic_dip_map) == "target"] <- "subunit"
corr_df <- merge(corr_df, gistic_dip_map, by = c("dataset", "subunit"), all.x = TRUE, sort = FALSE)
corr_df$abs_pearson_minus_spearman <- abs(corr_df$pearson_r - corr_df$spearman_rho)
corr_df$high_diploid_leverage_flag <- is.finite(corr_df$pct_diploid) &
  (corr_df$pct_diploid >= 85) &
  is.finite(corr_df$abs_pearson_minus_spearman) &
  (corr_df$abs_pearson_minus_spearman >= 0.20)

# Deterministic row ordering
corr_df <- corr_df[order(
  match(corr_df$version, c("CovariateAdj", "NoCovariate")),
  match(corr_df$subunit, CSN_SUBUNITS),
  match(corr_df$dataset, DATASETS),
  match(corr_df$modality, MODALITY_LEVELS)
), , drop = FALSE]
rownames(corr_df) <- NULL

# Pan-cancer correlation summary table (per subunit x modality x version)
corr_pancancer_summary <- corr_df %>%
  dplyr::group_by(version, subunit, modality) %>%
  dplyr::summarise(
    n_cohorts_tested       = sum(is.finite(pearson_r)),
    n_sig_fdr05            = sum(is_sig_fdr05, na.rm = TRUE),
    n_sig_pos_fdr05        = sum(is_sig_fdr05 & pearson_r > 0, na.rm = TRUE),
    n_sig_neg_fdr05        = sum(is_sig_fdr05 & pearson_r < 0, na.rm = TRUE),
    mean_pearson_r         = mean(pearson_r, na.rm = TRUE),
    median_pearson_r       = stats::median(pearson_r, na.rm = TRUE),
    min_pearson_r          = if (any(is.finite(pearson_r))) min(pearson_r, na.rm = TRUE) else NA_real_,
    max_pearson_r          = if (any(is.finite(pearson_r))) max(pearson_r, na.rm = TRUE) else NA_real_,
    median_spearman_rho    = stats::median(spearman_rho, na.rm = TRUE),
    total_samples_sum      = sum(n_samples[is.finite(pearson_r)], na.rm = TRUE),
    .groups                = "drop"
  ) %>%
  as.data.frame()

# ==============================================================================
# Section 6: Part 1A Plots - cBioPortal-Style Alteration Frequency Barplots
# ==============================================================================

message("\n[Plot 1A] Generating cBioPortal-style genomic alteration stacked barplots ...")

#' Build one cBioPortal-style alteration frequency stacked barplot
build_cbio_barplot <- function(summary_df,
                               target_name,
                               panel_tag   = NULL,
                               show_legend = TRUE) {
  sub_df <- summary_df[summary_df$target == target_name, , drop = FALSE]

  # Sort cohorts descending by total alteration frequency
  sub_df <- sub_df[order(-sub_df$pct_altered, sub_df$dataset), , drop = FALSE]
  ds_order <- sub_df$dataset

  long_df <- data.frame(
    dataset = rep(sub_df$dataset, times = 5L),
    alt_type = rep(
      c("Amplification", "Deep Deletion", "Mutation", "Structural Variant", "Multiple Alterations"),
      each = nrow(sub_df)
    ),
    pct = c(
      sub_df$pct_amplification,
      sub_df$pct_deep_deletion,
      sub_df$pct_mutation,
      sub_df$pct_structural_variant,
      sub_df$pct_multiple_alterations
    ),
    stringsAsFactors = FALSE
  )

  long_df$dataset  <- factor(long_df$dataset,  levels = ds_order)
  long_df$alt_type <- factor(long_df$alt_type, levels = CBIO_STACK_ORDER)

  y_max   <- max(sub_df$pct_altered, na.rm = TRUE)
  y_upper <- if (!is.finite(y_max) || y_max <= 0) 5 else max(y_max * 1.15, 2)

  p <- ggplot2::ggplot(long_df, ggplot2::aes(x = dataset, y = pct, fill = alt_type)) +
    ggplot2::geom_col(
      position  = ggplot2::position_stack(reverse = TRUE),
      width     = 0.72,
      color     = NA,
      key_glyph = "point"
    ) +
    ggplot2::scale_fill_manual(
      values = CBIO_COLORS,
      breaks = CBIO_LEGEND_ORDER,
      drop   = FALSE,
      name   = NULL
    ) +
    ggplot2::scale_y_continuous(
      breaks = scales::breaks_pretty(n = 5),
      labels = function(x) paste0(format(x, trim = TRUE, scientific = FALSE), "%"),
      expand = ggplot2::expansion(mult = c(0, 0.04))
    ) +
    ggplot2::coord_cartesian(ylim = c(0, y_upper)) +
    ggplot2::guides(
      fill = ggplot2::guide_legend(
        override.aes = list(shape = 21, size = 4.2, colour = "black", stroke = 0.65)
      )
    ) +
    ggplot2::labs(
      x     = NULL,
      y     = "Alteration Frequency",
      title = target_name,
      tag   = panel_tag
    ) +
    ggplot2::theme_classic(base_size = 11.5) +
    ggplot2::theme(
      axis.text.x      = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5,
                                               size = 10, color = "black"),
      axis.text.y      = ggplot2::element_text(size = 9.5, color = "black"),
      axis.title.y     = ggplot2::element_text(size = 10.5, face = "bold", color = "black"),
      axis.line        = ggplot2::element_line(color = "grey30", linewidth = 0.45),
      axis.ticks       = ggplot2::element_line(color = "grey30", linewidth = 0.40),
      plot.title       = ggplot2::element_text(size = 12, face = "bold", hjust = 0.5,
                                               margin = ggplot2::margin(b = 6)),
      plot.tag         = ggplot2::element_text(size = 13, face = "bold"),
      plot.tag.position = "topleft",
      legend.position  = if (show_legend) "right" else "none",
      legend.text      = ggplot2::element_text(size = 9.5, color = "black"),
      legend.key       = ggplot2::element_blank(),
      legend.key.height = grid::unit(0.55, "cm"),
      plot.background  = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin      = ggplot2::margin(10, 14, 10, 12)
    )

  p
}

cbio_plot_list <- list()
for (tgt in c("All CSN subunits", CSN_SUBUNITS)) {
  p_cbio <- build_cbio_barplot(cbio_summary_df, target_name = tgt, show_legend = TRUE)
  cbio_plot_list[[tgt]] <- p_cbio

  safe_tgt <- gsub(" ", "_", tgt, fixed = TRUE)
  out_base <- file.path(DIR_CBIO_INDIV, paste0("CPTAC_alteration_frequency_", safe_tgt))
  save_plot_pair(p_cbio, out_base = out_base, width = 7.4, height = 3.8)
  data.table::fwrite(
    cbio_summary_df[cbio_summary_df$target == tgt, , drop = FALSE],
    paste0(out_base, ".csv")
  )
}

# Combined 3-panel alteration frequency figure (All CSN, COPS7A, COPS7B)
key3_plots <- list(
  build_cbio_barplot(cbio_summary_df, "All CSN subunits", panel_tag = "A", show_legend = TRUE),
  build_cbio_barplot(cbio_summary_df, "COPS7A",           panel_tag = "B", show_legend = TRUE),
  build_cbio_barplot(cbio_summary_df, "COPS7B",           panel_tag = "C", show_legend = TRUE)
)
save_grid_multipanel(
  plot_list = key3_plots,
  out_base  = file.path(DIR_CBIO_COMB, "CPTAC_combined_All_CSN_COPS7A_COPS7B_alteration_frequency"),
  nrow      = 3L,
  ncol      = 1L,
  width     = 7.8,
  height    = 10.8
)

# Combined 11-panel alteration frequency figure (All CSN + 10 subunits)
all11_targets <- c("All CSN subunits", CSN_SUBUNITS)
all11_tags    <- LETTERS[seq_along(all11_targets)]
all11_plots   <- Map(
  function(tgt, tg) {
    build_cbio_barplot(cbio_summary_df, target_name = tgt, panel_tag = tg, show_legend = TRUE)
  },
  all11_targets, all11_tags
)
save_grid_multipanel(
  plot_list = all11_plots,
  out_base  = file.path(DIR_CBIO_COMB, "CPTAC_combined_ALL_CSN_and_10_subunits_alteration_frequency"),
  nrow      = 6L,
  ncol      = 2L,
  width     = 14.8,
  height    = 20.5
)

message("  Saved cBioPortal-style individual & combined alteration barplots.")

# ==============================================================================
# Section 7: Part 1B Plots - Full GISTIC2 SCNV Proportion Barplots
# ==============================================================================

message("\n[Plot 1B] Generating GISTIC2 SCNV frequency and 100% composition barplots ...")

#' Build non-diploid GISTIC2 SCNV frequency barplot
build_gistic_altered_barplot <- function(summary_df,
                                         target_name,
                                         panel_tag   = NULL,
                                         show_legend = TRUE) {
  sub_df <- summary_df[summary_df$target == target_name, , drop = FALSE]
  sub_df <- sub_df[order(-sub_df$pct_any_scnv, sub_df$dataset), , drop = FALSE]
  ds_order <- sub_df$dataset

  include_mult <- (target_name == "All CSN subunits")
  if (include_mult) {
    cats <- c(
      "Amplification (+2)", "Gain (+1)", "Shallow Deletion (-1)",
      "Deep Deletion (-2)", "Multiple CNV Types"
    )
    vals <- c(
      sub_df$pct_amplification, sub_df$pct_gain, sub_df$pct_shallow_deletion,
      sub_df$pct_deep_deletion, sub_df$pct_multiple_cnv_types
    )
    stk_ord <- GISTIC_ALT_STACK_ORDER
    leg_ord <- GISTIC_ALT_LEGEND_ORDER
    pal_use <- GISTIC_ALT_COLORS
  } else {
    cats <- c("Amplification (+2)", "Gain (+1)", "Shallow Deletion (-1)", "Deep Deletion (-2)")
    vals <- c(
      sub_df$pct_amplification, sub_df$pct_gain,
      sub_df$pct_shallow_deletion, sub_df$pct_deep_deletion
    )
    stk_ord <- setdiff(GISTIC_ALT_STACK_ORDER, "Multiple CNV Types")
    leg_ord <- setdiff(GISTIC_ALT_LEGEND_ORDER, "Multiple CNV Types")
    pal_use <- GISTIC_ALT_COLORS[leg_ord]
  }

  long_df <- data.frame(
    dataset  = rep(sub_df$dataset, times = length(cats)),
    cnv_type = rep(cats, each = nrow(sub_df)),
    pct      = vals,
    stringsAsFactors = FALSE
  )
  long_df$dataset  <- factor(long_df$dataset,  levels = ds_order)
  long_df$cnv_type <- factor(long_df$cnv_type, levels = stk_ord)

  y_max   <- max(sub_df$pct_any_scnv, na.rm = TRUE)
  y_upper <- if (!is.finite(y_max) || y_max <= 0) 10 else min(100, max(y_max * 1.12, 5))

  ggplot2::ggplot(long_df, ggplot2::aes(x = dataset, y = pct, fill = cnv_type)) +
    ggplot2::geom_col(
      position  = ggplot2::position_stack(reverse = TRUE),
      width     = 0.72,
      color     = NA,
      key_glyph = "point"
    ) +
    ggplot2::scale_fill_manual(
      values = pal_use,
      breaks = leg_ord,
      drop   = FALSE,
      name   = "GISTIC2 SCNV"
    ) +
    ggplot2::scale_y_continuous(
      breaks = scales::breaks_pretty(n = 5),
      labels = function(x) paste0(format(x, trim = TRUE, scientific = FALSE), "%"),
      expand = ggplot2::expansion(mult = c(0, 0.04))
    ) +
    ggplot2::coord_cartesian(ylim = c(0, y_upper)) +
    ggplot2::guides(
      fill = ggplot2::guide_legend(
        override.aes = list(shape = 21, size = 4.0, colour = "black", stroke = 0.60)
      )
    ) +
    ggplot2::labs(
      x     = NULL,
      y     = "SCNV Frequency (%)",
      title = target_name,
      tag   = panel_tag
    ) +
    ggplot2::theme_classic(base_size = 11.5) +
    ggplot2::theme(
      axis.text.x       = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5,
                                                size = 10, color = "black"),
      axis.text.y       = ggplot2::element_text(size = 9.5, color = "black"),
      axis.title.y      = ggplot2::element_text(size = 10.5, face = "bold", color = "black"),
      axis.line         = ggplot2::element_line(color = "grey30", linewidth = 0.45),
      axis.ticks        = ggplot2::element_line(color = "grey30", linewidth = 0.40),
      plot.title        = ggplot2::element_text(size = 12, face = "bold", hjust = 0.5,
                                                margin = ggplot2::margin(b = 6)),
      plot.tag          = ggplot2::element_text(size = 13, face = "bold"),
      plot.tag.position = "topleft",
      legend.position   = if (show_legend) "right" else "none",
      legend.title      = ggplot2::element_text(size = 9.5, face = "bold"),
      legend.text       = ggplot2::element_text(size = 9, color = "black"),
      legend.key        = ggplot2::element_blank(),
      legend.key.height = grid::unit(0.55, "cm"),
      plot.background   = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background  = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin       = ggplot2::margin(10, 14, 10, 12)
    )
}

# 7a. Individual & combined non-diploid SCNV frequency barplots
gistic_alt_plots <- list()
for (tgt in c("All CSN subunits", CSN_SUBUNITS)) {
  p_ga <- build_gistic_altered_barplot(gistic_summary_df, target_name = tgt, show_legend = TRUE)
  gistic_alt_plots[[tgt]] <- p_ga
  safe_tgt <- gsub(" ", "_", tgt, fixed = TRUE)
  out_base <- file.path(DIR_GISTIC_ALT, paste0("CPTAC_GISTIC2_SCNV_frequency_", safe_tgt))
  save_plot_pair(p_ga, out_base = out_base, width = 7.6, height = 3.9)
  data.table::fwrite(
    gistic_summary_df[gistic_summary_df$target == tgt, , drop = FALSE],
    paste0(out_base, ".csv")
  )
}

# Combined 3-panel GISTIC2 SCNV frequency (All CSN subunits, COPS7A, COPS7B)
gistic_key3 <- list(
  build_gistic_altered_barplot(gistic_summary_df, "All CSN subunits", panel_tag = "A"),
  build_gistic_altered_barplot(gistic_summary_df, "COPS7A",           panel_tag = "B"),
  build_gistic_altered_barplot(gistic_summary_df, "COPS7B",           panel_tag = "C")
)
save_grid_multipanel(
  plot_list = gistic_key3,
  out_base  = file.path(DIR_GISTIC_ALT, "CPTAC_GISTIC2_combined_All_CSN_COPS7A_COPS7B"),
  nrow      = 3L,
  ncol      = 1L,
  width     = 8.0,
  height    = 11.0
)

# Combined 10-subunit GISTIC2 SCNV frequency grid
gistic_sub10 <- Map(
  function(sub, tg) build_gistic_altered_barplot(gistic_summary_df, sub, panel_tag = tg),
  CSN_SUBUNITS, LETTERS[seq_along(CSN_SUBUNITS)]
)
save_grid_multipanel(
  plot_list = gistic_sub10,
  out_base  = file.path(DIR_GISTIC_ALT, "CPTAC_GISTIC2_combined_all_10_subunits"),
  nrow      = 5L,
  ncol      = 2L,
  width     = 15.0,
  height    = 17.5
)

# 7b. 100% Stacked 5-tier GISTIC2 Composition Barplots (including Diploid)
sub_gistic_df <- gistic_summary_df[gistic_summary_df$target %in% CSN_SUBUNITS, , drop = FALSE]
comp_long_df <- data.frame(
  dataset = rep(sub_gistic_df$dataset, times = 5L),
  subunit = rep(sub_gistic_df$target,  times = 5L),
  cnv_state = rep(GISTIC_FULL_LEVELS, each = nrow(sub_gistic_df)),
  pct = c(
    sub_gistic_df$pct_amplification,
    sub_gistic_df$pct_gain,
    sub_gistic_df$pct_diploid,
    sub_gistic_df$pct_shallow_deletion,
    sub_gistic_df$pct_deep_deletion
  ),
  stringsAsFactors = FALSE
)
comp_long_df$dataset   <- factor(comp_long_df$dataset,   levels = DATASETS)
comp_long_df$subunit   <- factor(comp_long_df$subunit,   levels = CSN_SUBUNITS)
comp_long_df$cnv_state <- factor(comp_long_df$cnv_state, levels = GISTIC_FULL_LEVELS)

# Per-subunit 100% composition barplots
for (sub in CSN_SUBUNITS) {
  df_s <- comp_long_df[comp_long_df$subunit == sub, , drop = FALSE]
  p_comp <- ggplot2::ggplot(df_s, ggplot2::aes(x = dataset, y = pct, fill = cnv_state)) +
    ggplot2::geom_col(position = "stack", width = 0.72, color = "white", linewidth = 0.2) +
    ggplot2::scale_fill_manual(
      values = GISTIC_FULL_COLORS,
      breaks = GISTIC_FULL_LEVELS,
      drop   = FALSE,
      name   = "GISTIC2 State"
    ) +
    ggplot2::scale_y_continuous(
      breaks = seq(0, 100, by = 25),
      labels = function(x) paste0(x, "%"),
      expand = ggplot2::expansion(mult = c(0, 0.02))
    ) +
    ggplot2::coord_cartesian(ylim = c(0, 100)) +
    ggplot2::labs(
      x     = "CPTAC Cohort",
      y     = "Proportion of Tumors (%)",
      title = sprintf("%s Copy Number Variation Composition Across CPTAC Cohorts", sub)
    ) +
    ggplot2::theme_classic(base_size = 11.5) +
    ggplot2::theme(
      axis.text.x      = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1,
                                               size = 10, color = "black"),
      axis.text.y      = ggplot2::element_text(size = 9.5, color = "black"),
      axis.title       = ggplot2::element_text(size = 10.5, face = "bold"),
      plot.title       = ggplot2::element_text(size = 12, face = "bold", hjust = 0.5),
      legend.position  = "right",
      legend.title     = ggplot2::element_text(size = 9.5, face = "bold"),
      legend.text      = ggplot2::element_text(size = 9),
      plot.background  = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin      = ggplot2::margin(10, 12, 10, 10)
    )

  save_plot_pair(
    p_comp,
    out_base = file.path(DIR_GISTIC_COMP, paste0("CPTAC_GISTIC2_100pct_composition_", sub)),
    width    = 7.8,
    height   = 4.4
  )
}

# Pan-cancer faceted 10-subunit 100% composition overview
p_comp_all <- ggplot2::ggplot(comp_long_df, ggplot2::aes(x = dataset, y = pct, fill = cnv_state)) +
  ggplot2::geom_col(position = "stack", width = 0.74, color = "white", linewidth = 0.15) +
  ggplot2::facet_wrap(~ subunit, nrow = 2L, ncol = 5L) +
  ggplot2::scale_fill_manual(
    values = GISTIC_FULL_COLORS,
    breaks = GISTIC_FULL_LEVELS,
    drop   = FALSE,
    name   = "GISTIC2 State"
  ) +
  ggplot2::scale_y_continuous(
    breaks = seq(0, 100, by = 25),
    labels = function(x) paste0(x, "%"),
    expand = ggplot2::expansion(mult = c(0, 0.02))
  ) +
  ggplot2::coord_cartesian(ylim = c(0, 100)) +
  ggplot2::labs(
    x     = "CPTAC Cohort",
    y     = "Proportion of Tumors (%)",
    title = "CSN Subunits GISTIC2 Copy Number Composition Across 10 CPTAC Cohorts"
  ) +
  ggplot2::theme_classic(base_size = 11) +
  ggplot2::theme(
    strip.background = ggplot2::element_rect(fill = "grey94", color = "grey60", linewidth = 0.4),
    strip.text       = ggplot2::element_text(size = 10.5, face = "bold"),
    axis.text.x      = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5,
                                             size = 8.5, color = "black"),
    axis.text.y      = ggplot2::element_text(size = 8.5, color = "black"),
    axis.title       = ggplot2::element_text(size = 11, face = "bold"),
    plot.title       = ggplot2::element_text(size = 13, face = "bold", hjust = 0.5,
                                             margin = ggplot2::margin(b = 8)),
    legend.position  = "bottom",
    legend.title     = ggplot2::element_text(size = 10, face = "bold"),
    legend.text      = ggplot2::element_text(size = 9.5),
    panel.spacing    = grid::unit(0.8, "lines"),
    plot.background  = ggplot2::element_rect(fill = "white", colour = NA),
    panel.background = ggplot2::element_rect(fill = "white", colour = NA),
    plot.margin      = ggplot2::margin(10, 12, 10, 10)
  )

save_plot_pair(
  p_comp_all,
  out_base = file.path(DIR_GISTIC_COMP, "CPTAC_GISTIC2_100pct_composition_ALL_10_subunits"),
  width    = 15.5,
  height   = 7.2
)

message("  Saved GISTIC2 SCNV frequency and 100% composition barplots.")

# ==============================================================================
# Section 8: Part 2 Plots - Annotated SCNV vs RNA / Protein Bubble Plots
# ==============================================================================

message("\n[Plot 2] Generating annotated SCNV vs RNA / protein correlation bubble plots ...")

#' Generate one per-subunit cross-dataset annotated correlation bubble plot
generate_scnv_subunit_bubble_plot <- function(
    corr_table,
    subunit_name,
    version_name,
    output_dir,
    datasets       = DATASETS,
    fdr_cutoff     = FDR_SIG_CUTOFF,
    fdr_cap        = NEG_LOG10_FDR_CAP,
    size_range     = BUBBLE_SIZE_RANGE,
    text_size      = BUBBLE_TEXT_SIZE,
    r_white_cutoff = R_WHITE_TEXT_CUTOFF,
    dpi            = OUT_DPI
) {
  df_sub <- corr_table[
    corr_table$subunit == subunit_name & corr_table$version == version_name,
    ,
    drop = FALSE
  ]

  # Keep evaluable rows (insufficient cohorts remain blank on grid)
  plot_data <- df_sub[is.finite(df_sub$pearson_r) & is.finite(df_sub$BH_FDR), , drop = FALSE]
  if (nrow(plot_data) == 0L) {
    message(sprintf("  [Skip] No finite correlation records for %s (%s).",
                    subunit_name, version_name))
    return(invisible(NULL))
  }

  # Clamp -log10(BH FDR) to [0, fdr_cap] for uniform cross-subunit bubble sizing
  plot_data$neg_log10_fdr_plot <- pmin(pmax(plot_data$neg_log10_fdr, 0), fdr_cap)
  plot_data$border_thickness   <- ifelse(plot_data$is_sig_fdr05, STROKE_SIG, STROKE_NONSIG)

  # Avoid ugly "-0.00" strings when rounding very small negative values
  r_clean <- ifelse(abs(plot_data$pearson_r) < 0.005, 0, plot_data$pearson_r)
  plot_data$r_label    <- sprintf("%.2f", r_clean)
  plot_data$text_color <- ifelse(abs(plot_data$pearson_r) >= r_white_cutoff, "white", "black")

  # Lock x-axis (modality) and y-axis (alphabetical cohort) factor order
  plot_data$modality <- factor(plot_data$modality, levels = MODALITY_LEVELS)
  plot_data$dataset  <- factor(plot_data$dataset,  levels = rev(sort(datasets)))

  fill_legend_title <- if (version_name == "CovariateAdj") {
    "Partial\nPearson r"
  } else {
    "Pearson r"
  }
  caption_txt <- if (version_name == "CovariateAdj") {
    sprintf(
      "Covariates: Sex, Age, WES_purity (partial Pearson r)\nThick border: BH FDR < %.2g | Size capped at -log10(FDR) = %g",
      fdr_cutoff, fdr_cap
    )
  } else {
    sprintf(
      "Unadjusted Pearson r\nThick border: BH FDR < %.2g | Size capped at -log10(FDR) = %g",
      fdr_cutoff, fdr_cap
    )
  }

  size_breaks <- sort(unique(c(0, 2, 5, fdr_cap)))
  size_labels <- ifelse(
    size_breaks >= fdr_cap,
    paste0(">= ", fdr_cap),
    as.character(size_breaks)
  )

  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = modality, y = dataset)) +
    ggplot2::geom_point(
      ggplot2::aes(
        size   = neg_log10_fdr_plot,
        fill   = pearson_r,
        stroke = border_thickness
      ),
      shape = 21,
      color = "black"
    ) +
    ggplot2::geom_text(
      ggplot2::aes(label = r_label, color = text_color),
      size        = text_size,
      fontface    = "bold",
      show.legend = FALSE
    ) +
    ggplot2::scale_color_identity(guide = "none") +
    ggplot2::scale_fill_gradient2(
      low      = COLOR_CORR_LOW,
      mid      = COLOR_CORR_MID,
      high     = COLOR_CORR_HIGH,
      midpoint = 0,
      limits   = c(-1, 1),
      breaks   = c(-1, -0.5, 0, 0.5, 1),
      oob      = scales::squish,
      name     = fill_legend_title
    ) +
    ggplot2::scale_size_continuous(
      range  = size_range,
      limits = c(0, fdr_cap),
      breaks = size_breaks,
      labels = size_labels,
      name   = expression(-log[10](BH~FDR))
    ) +
    ggplot2::scale_continuous_identity(aesthetics = "stroke") +
    ggplot2::guides(
      fill = ggplot2::guide_colorbar(
        order = 1,
        theme = ggplot2::theme(
          legend.key.height = grid::unit(3.6, "cm"),
          legend.key.width  = grid::unit(0.45, "cm")
        )
      ),
      size = ggplot2::guide_legend(
        order        = 2,
        override.aes = list(fill = "grey85", color = "black", stroke = 0.6)
      ),
      stroke = "none",
      color  = "none"
    ) +
    ggplot2::scale_x_discrete(
      labels = MODALITY_LABELS,
      drop   = FALSE,
      expand = ggplot2::expansion(add = c(0.65, 0.65))
    ) +
    ggplot2::scale_y_discrete(
      drop   = FALSE,
      expand = ggplot2::expansion(add = c(0.65, 0.65))
    ) +
    ggplot2::labs(
      x       = NULL,
      y       = "CPTAC Cohort",
      title   = sprintf("%s: SCNV vs mRNA & Protein", subunit_name),
      caption = caption_txt
    ) +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(
      axis.text.x       = ggplot2::element_text(size = 10.5, face = "bold", color = "black"),
      axis.text.y       = ggplot2::element_text(size = 10.5, color = "black"),
      axis.title.y      = ggplot2::element_text(size = 11.5, face = "bold", color = "black"),
      plot.title        = ggplot2::element_text(size = 13, face = "bold", hjust = 0.5,
                                                margin = ggplot2::margin(b = 8)),
      plot.caption      = ggplot2::element_text(size = 7.6, hjust = 1, color = "grey30",
                                                margin = ggplot2::margin(t = 8)),
      legend.position   = "right",
      legend.title      = ggplot2::element_text(size = 9.5, face = "bold"),
      legend.text       = ggplot2::element_text(size = 9),
      legend.key        = ggplot2::element_blank(),
      legend.key.height = grid::unit(1.05, "cm"),
      legend.key.width  = grid::unit(1.05, "cm"),
      panel.grid.major  = ggplot2::element_line(color = "grey90", linewidth = 0.35),
      panel.border      = ggplot2::element_rect(color = "grey45", fill = NA, linewidth = 0.5),
      axis.line         = ggplot2::element_blank(),
      plot.background   = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background  = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin       = ggplot2::margin(10, 12, 10, 10)
    )

  out_base <- file.path(
    output_dir,
    sprintf("SCNV_correlation_bubble_plot_%s_%s", version_name, subunit_name)
  )
  save_plot_pair(p, out_base = out_base, width = 5.4, height = 7.6, dpi = dpi)

  # Export deterministic source data table (preserving alphabetical cohort order)
  export_df <- df_sub[order(match(df_sub$dataset, sort(datasets)),
                            match(df_sub$modality, MODALITY_LEVELS)), , drop = FALSE]
  data.table::fwrite(export_df, paste0(out_base, ".csv"))

  invisible(p)
}

#' Generate a combined 10-subunit faceted overview bubble plot (2 x 5 layout)
generate_scnv_combined_bubble_plot <- function(
    corr_table,
    version_name,
    output_dir,
    datasets       = DATASETS,
    fdr_cutoff     = FDR_SIG_CUTOFF,
    fdr_cap        = NEG_LOG10_FDR_CAP,
    r_white_cutoff = R_WHITE_TEXT_CUTOFF,
    dpi            = OUT_DPI
) {
  plot_data <- corr_table[
    corr_table$version == version_name &
      is.finite(corr_table$pearson_r) &
      is.finite(corr_table$BH_FDR),
    ,
    drop = FALSE
  ]
  if (nrow(plot_data) == 0L) return(invisible(NULL))

  plot_data$neg_log10_fdr_plot <- pmin(pmax(plot_data$neg_log10_fdr, 0), fdr_cap)
  plot_data$border_thickness   <- ifelse(plot_data$is_sig_fdr05, 1.35, 0.35)
  r_clean <- ifelse(abs(plot_data$pearson_r) < 0.005, 0, plot_data$pearson_r)
  plot_data$r_label    <- sprintf("%.2f", r_clean)
  plot_data$text_color <- ifelse(abs(plot_data$pearson_r) >= r_white_cutoff, "white", "black")

  plot_data$subunit  <- factor(plot_data$subunit,  levels = CSN_SUBUNITS)
  plot_data$modality <- factor(plot_data$modality, levels = MODALITY_LEVELS)
  plot_data$dataset  <- factor(plot_data$dataset,  levels = rev(sort(datasets)))

  fill_legend_title <- if (version_name == "CovariateAdj") {
    "Partial\nPearson r"
  } else {
    "Pearson r"
  }
  title_txt <- if (version_name == "CovariateAdj") {
    "CSN Subunits: Covariate-Adjusted SCNV vs mRNA & Protein Correlations Across CPTAC Cohorts"
  } else {
    "CSN Subunits: Unadjusted SCNV vs mRNA & Protein Correlations Across CPTAC Cohorts"
  }
  caption_txt <- if (version_name == "CovariateAdj") {
    sprintf(
      "Adjusted for Sex, Age, and WES_purity | Thick black border: BH FDR < %.2g (scope: %s) | Bubble size capped at -log10(FDR) = %g | Blank cells: n < %d",
      fdr_cutoff, FDR_SCOPE, fdr_cap, MIN_SAMPLES_CORR
    )
  } else {
    sprintf(
      "Unadjusted Pearson correlation | Thick black border: BH FDR < %.2g (scope: %s) | Bubble size capped at -log10(FDR) = %g | Blank cells: n < %d",
      fdr_cutoff, FDR_SCOPE, fdr_cap, MIN_SAMPLES_CORR
    )
  }

  size_breaks <- sort(unique(c(0, 2, 5, fdr_cap)))
  size_labels <- ifelse(
    size_breaks >= fdr_cap,
    paste0(">= ", fdr_cap),
    as.character(size_breaks)
  )

  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = modality, y = dataset)) +
    ggplot2::geom_point(
      ggplot2::aes(
        size   = neg_log10_fdr_plot,
        fill   = pearson_r,
        stroke = border_thickness
      ),
      shape = 21,
      color = "black"
    ) +
    ggplot2::geom_text(
      ggplot2::aes(label = r_label, color = text_color),
      size        = 2.15,
      fontface    = "bold",
      show.legend = FALSE
    ) +
    ggplot2::facet_wrap(~ subunit, nrow = 2L, ncol = 5L) +
    ggplot2::scale_color_identity(guide = "none") +
    ggplot2::scale_fill_gradient2(
      low      = COLOR_CORR_LOW,
      mid      = COLOR_CORR_MID,
      high     = COLOR_CORR_HIGH,
      midpoint = 0,
      limits   = c(-1, 1),
      breaks   = c(-1, -0.5, 0, 0.5, 1),
      oob      = scales::squish,
      name     = fill_legend_title
    ) +
    ggplot2::scale_size_continuous(
      range  = c(6.6, 11.4),
      limits = c(0, fdr_cap),
      breaks = size_breaks,
      labels = size_labels,
      name   = expression(-log[10](BH~FDR))
    ) +
    ggplot2::scale_continuous_identity(aesthetics = "stroke") +
    ggplot2::guides(
      fill = ggplot2::guide_colorbar(
        order = 1,
        theme = ggplot2::theme(
          legend.key.height = grid::unit(4.0, "cm"),
          legend.key.width  = grid::unit(0.45, "cm")
        )
      ),
      size = ggplot2::guide_legend(
        order        = 2,
        override.aes = list(fill = "grey85", color = "black", stroke = 0.55)
      ),
      stroke = "none",
      color  = "none"
    ) +
    ggplot2::scale_x_discrete(
      labels = MODALITY_LABELS,
      drop   = FALSE,
      expand = ggplot2::expansion(add = c(0.65, 0.65))
    ) +
    ggplot2::scale_y_discrete(
      drop   = FALSE,
      expand = ggplot2::expansion(add = c(0.65, 0.65))
    ) +
    ggplot2::labs(
      x       = NULL,
      y       = "CPTAC Cohort",
      title   = title_txt,
      caption = caption_txt
    ) +
    ggplot2::theme_classic(base_size = 11.5) +
    ggplot2::theme(
      strip.background  = ggplot2::element_rect(fill = "grey94", color = "grey55", linewidth = 0.45),
      strip.text        = ggplot2::element_text(size = 11, face = "bold"),
      axis.text.x       = ggplot2::element_text(size = 8.8, face = "bold", color = "black"),
      axis.text.y       = ggplot2::element_text(size = 9.2, color = "black"),
      axis.title.y      = ggplot2::element_text(size = 11.5, face = "bold"),
      plot.title        = ggplot2::element_text(size = 13.5, face = "bold", hjust = 0.5,
                                                margin = ggplot2::margin(b = 10)),
      plot.caption      = ggplot2::element_text(size = 8.5, hjust = 1, color = "grey30",
                                                margin = ggplot2::margin(t = 8)),
      legend.position   = "right",
      legend.title      = ggplot2::element_text(size = 9.8, face = "bold"),
      legend.text       = ggplot2::element_text(size = 9),
      legend.key        = ggplot2::element_blank(),
      legend.key.height = grid::unit(0.90, "cm"),
      legend.key.width  = grid::unit(0.90, "cm"),
      panel.grid.major  = ggplot2::element_line(color = "grey90", linewidth = 0.30),
      panel.border      = ggplot2::element_rect(color = "grey50", fill = NA, linewidth = 0.45),
      axis.line         = ggplot2::element_blank(),
      panel.spacing     = grid::unit(0.85, "lines"),
      plot.background   = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background  = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin       = ggplot2::margin(10, 14, 10, 10)
    )

  out_base <- file.path(
    output_dir,
    sprintf("SCNV_correlation_bubble_plot_%s_ALL_10_subunits", version_name)
  )
  save_plot_pair(p, out_base = out_base, width = 16.5, height = 12.2, dpi = dpi)
  invisible(p)
}

# Generate CovariateAdj bubble plots (individual + combined)
for (sub in CSN_SUBUNITS) {
  generate_scnv_subunit_bubble_plot(
    corr_table   = corr_df,
    subunit_name = sub,
    version_name = "CovariateAdj",
    output_dir   = DIR_BUBBLE_ADJ
  )
}
generate_scnv_combined_bubble_plot(
  corr_table   = corr_df,
  version_name = "CovariateAdj",
  output_dir   = DIR_BUBBLE_ADJ
)

# Generate optional unadjusted (NoCovariate) sensitivity bubble plots
if (GENERATE_UNADJUSTED_BUBBLE_PLOTS) {
  for (sub in CSN_SUBUNITS) {
    generate_scnv_subunit_bubble_plot(
      corr_table   = corr_df,
      subunit_name = sub,
      version_name = "NoCovariate",
      output_dir   = DIR_BUBBLE_RAW
    )
  }
  generate_scnv_combined_bubble_plot(
    corr_table   = corr_df,
    version_name = "NoCovariate",
    output_dir   = DIR_BUBBLE_RAW
  )
}

message("  Saved per-subunit and combined SCNV correlation bubble plots.")

# ==============================================================================
# Section 9: Part 3 - Pan-Cancer GISTIC2 Dosage Boxplots & Group Tests
# ==============================================================================

message("\n[Plot 3] Running GISTIC2 dosage group comparisons and pan-cancer boxplots ...")

gistic_label_map <- c(
  "-2" = "Deep Del\n(-2)",
  "-1" = "Shallow Del\n(-1)",
  "0"  = "Diploid\n(0)",
  "1"  = "Gain\n(+1)",
  "2"  = "Amp\n(+2)"
)
gistic_box_levels <- unname(gistic_label_map[c("-2", "-1", "0", "1", "2")])
gistic_box_colors <- setNames(
  c("#2166AC", "#92C5DE", "#D9D9D9", "#F4A582", "#B2182B"),
  gistic_box_levels
)

#' Run Kruskal-Wallis, Spearman trend, and Wilcoxon vs Diploid group tests
run_gistic_dosage_tests <- function(df_slice,
                                    scope_label,
                                    subunit_name,
                                    modality_name,
                                    value_col,
                                    min_group_n = MIN_GROUP_WILCOX) {
  ok <- is.finite(df_slice$gistic_num) & is.finite(df_slice[[value_col]])
  d  <- df_slice[ok, , drop = FALSE]
  n_tot <- nrow(d)

  g_vals <- d$gistic_num
  y_vals <- d[[value_col]]

  kw_p <- NA_real_
  if (n_tot >= 6L && length(unique(g_vals)) >= 2L) {
    kw_p <- tryCatch(stats::kruskal.test(y_vals ~ factor(g_vals))$p.value,
                     error = function(e) NA_real_)
  }

  sp_rho <- NA_real_
  sp_p   <- NA_real_
  if (n_tot >= MIN_SAMPLES_CORR &&
      length(unique(g_vals)) >= 2L &&
      is.finite(stats::sd(y_vals)) && stats::sd(y_vals) > 0) {
    ct <- tryCatch(
      suppressWarnings(stats::cor.test(g_vals, y_vals, method = "spearman", exact = FALSE)),
      error = function(e) NULL
    )
    if (!is.null(ct)) {
      sp_rho <- unname(as.numeric(ct$estimate))
      sp_p   <- as.numeric(ct$p.value)
    }
  }

  # Normal-approximation Wilcoxon p-value via lower-tail pnorm
  wilcox_asymptotic_p <- function(x, y, correct = TRUE) {
    n1     <- as.numeric(length(x))
    n2     <- as.numeric(length(y))
    r      <- rank(c(x, y))
    stat   <- sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2
    n_ties <- table(r)
    z_num  <- stat - n1 * n2 / 2
    sigma  <- sqrt(
      (n1 * n2 / 12) * ((n1 + n2 + 1) - sum(n_ties^3 - n_ties) / ((n1 + n2) * (n1 + n2 - 1)))
    )
    if (!is.finite(sigma) || sigma <= 0) return(NA_real_)
    corr_term <- if (isTRUE(correct)) sign(z_num) * 0.5 else 0
    z <- (z_num - corr_term) / sigma
    2 * stats::pnorm(-abs(z))
  }

  safe_wilcox <- function(grp_a, grp_b) {
    if (length(grp_a) < min_group_n || length(grp_b) < min_group_n) {
      return(list(diff_med = NA_real_, p = NA_real_))
    }
    p_w <- if (length(grp_a) >= 50L || length(grp_b) >= 50L || anyDuplicated(c(grp_a, grp_b)) > 0L) {
      wilcox_asymptotic_p(grp_a, grp_b, correct = TRUE)
    } else {
      pw <- tryCatch(stats::wilcox.test(grp_a, grp_b)$p.value, error = function(e) NA_real_)
      if (!is.finite(pw) || pw <= 0) wilcox_asymptotic_p(grp_a, grp_b, correct = TRUE) else pw
    }
    list(diff_med = stats::median(grp_a) - stats::median(grp_b), p = p_w)
  }

  y_dip      <- y_vals[g_vals == 0L]
  y_gain_amp <- y_vals[g_vals %in% c(1L, 2L)]
  y_amp      <- y_vals[g_vals == 2L]
  y_del_any  <- y_vals[g_vals %in% c(-2L, -1L)]

  w_ga  <- safe_wilcox(y_gain_amp, y_dip)
  w_amp <- safe_wilcox(y_amp,      y_dip)
  w_del <- safe_wilcox(y_del_any,  y_dip)

  data.frame(
    scope                     = scope_label,
    subunit                   = subunit_name,
    modality                  = modality_name,
    n_total                   = as.integer(n_tot),
    n_deep_del                = as.integer(sum(g_vals == -2L)),
    n_shallow_del             = as.integer(sum(g_vals == -1L)),
    n_diploid                 = as.integer(sum(g_vals == 0L)),
    n_gain                    = as.integer(sum(g_vals == 1L)),
    n_amp                     = as.integer(sum(g_vals == 2L)),
    kruskal_p                 = kw_p,
    gistic_spearman_rho       = sp_rho,
    gistic_spearman_p         = sp_p,
    median_diff_GainAmp_vs_Dip = w_ga$diff_med,
    wilcox_p_GainAmp_vs_Dip    = w_ga$p,
    median_diff_Amp_vs_Dip     = w_amp$diff_med,
    wilcox_p_Amp_vs_Dip        = w_amp$p,
    median_diff_Del_vs_Dip     = w_del$diff_med,
    wilcox_p_Del_vs_Dip        = w_del$p,
    stringsAsFactors           = FALSE
  )
}

dosage_tests_list <- list()

for (sub in CSN_SUBUNITS) {
  for (mod in c("RNA level", "Protein level")) {
    # Pan-cancer pooled test on within-cohort z-scores
    df_pan <- dosage_long_df[
      dosage_long_df$subunit == sub & dosage_long_df$modality == mod,
      ,
      drop = FALSE
    ]
    dosage_tests_list[[paste("PanCancer", sub, mod, sep = "|")]] <- run_gistic_dosage_tests(
      df_slice      = df_pan,
      scope_label   = "PanCancer_zscore",
      subunit_name  = sub,
      modality_name = mod,
      value_col     = "expr_zscore"
    )

    # Per-cohort tests on raw log2 expression
    for (ds in DATASETS) {
      df_ds <- df_pan[df_pan$dataset == ds, , drop = FALSE]
      dosage_tests_list[[paste(ds, sub, mod, sep = "|")]] <- run_gistic_dosage_tests(
        df_slice      = df_ds,
        scope_label   = ds,
        subunit_name  = sub,
        modality_name = mod,
        value_col     = "expr_raw"
      )
    }
  }
}

dosage_tests_df <- as.data.frame(data.table::rbindlist(dosage_tests_list, use.names = TRUE))

# BH FDR adjustment separately for Pan-cancer pooled vs per-cohort tests
dosage_tests_df$kruskal_BH_FDR                <- NA_real_
dosage_tests_df$gistic_spearman_BH_FDR        <- NA_real_
dosage_tests_df$wilcox_BH_FDR_GainAmp_vs_Dip  <- NA_real_
dosage_tests_df$wilcox_BH_FDR_Amp_vs_Dip      <- NA_real_
dosage_tests_df$wilcox_BH_FDR_Del_vs_Dip      <- NA_real_

for (is_pan in c(TRUE, FALSE)) {
  mask <- if (is_pan) {
    dosage_tests_df$scope == "PanCancer_zscore"
  } else {
    dosage_tests_df$scope != "PanCancer_zscore"
  }
  for (pair in list(
    c("kruskal_p",               "kruskal_BH_FDR"),
    c("gistic_spearman_p",       "gistic_spearman_BH_FDR"),
    c("wilcox_p_GainAmp_vs_Dip", "wilcox_BH_FDR_GainAmp_vs_Dip"),
    c("wilcox_p_Amp_vs_Dip",     "wilcox_BH_FDR_Amp_vs_Dip"),
    c("wilcox_p_Del_vs_Dip",     "wilcox_BH_FDR_Del_vs_Dip")
  )) {
    idx <- which(mask & is.finite(dosage_tests_df[[pair[1L]]]))
    if (length(idx) > 0L) {
      dosage_tests_df[[pair[2L]]][idx] <- stats::p.adjust(
        dosage_tests_df[[pair[1L]]][idx], method = "BH"
      )
    }
  }
}

if (GENERATE_GISTIC_DOSAGE_BOXPLOTS) {
  pan_box_df <- dosage_long_df[
    is.finite(dosage_long_df$gistic_num) & is.finite(dosage_long_df$expr_zscore),
    ,
    drop = FALSE
  ]
  pan_box_df$gistic_label <- factor(
    unname(gistic_label_map[as.character(pan_box_df$gistic_num)]),
    levels = gistic_box_levels
  )
  pan_box_df$modality <- factor(pan_box_df$modality, levels = c("RNA level", "Protein level"))
  pan_box_df$subunit  <- factor(pan_box_df$subunit,  levels = CSN_SUBUNITS)

  for (sub in CSN_SUBUNITS) {
    df_s <- pan_box_df[pan_box_df$subunit == sub, , drop = FALSE]
    if (nrow(df_s) == 0L) next

    # Build per-facet Kruskal-Wallis + Spearman annotation strip
    t_rna  <- dosage_tests_df[dosage_tests_df$scope == "PanCancer_zscore" &
                                dosage_tests_df$subunit == sub &
                                dosage_tests_df$modality == "RNA level", , drop = FALSE]
    t_prot <- dosage_tests_df[dosage_tests_df$scope == "PanCancer_zscore" &
                                dosage_tests_df$subunit == sub &
                                dosage_tests_df$modality == "Protein level", , drop = FALSE]

    rho_rna_str  <- if (nrow(t_rna) > 0L && is.finite(t_rna$gistic_spearman_rho[1L])) {
      sprintf("%.2f", t_rna$gistic_spearman_rho[1L])
    } else {
      "NA"
    }
    rho_prot_str <- if (nrow(t_prot) > 0L && is.finite(t_prot$gistic_spearman_rho[1L])) {
      sprintf("%.2f", t_prot$gistic_spearman_rho[1L])
    } else {
      "NA"
    }
    kw_rna_str  <- if (nrow(t_rna) > 0L) format_pval(t_rna$kruskal_BH_FDR[1L]) else "NA"
    kw_prot_str <- if (nrow(t_prot) > 0L) format_pval(t_prot$kruskal_BH_FDR[1L]) else "NA"

    facet_labels <- c(
      "RNA level"     = sprintf("RNA level\n(KW FDR = %s, rho = %s)", kw_rna_str, rho_rna_str),
      "Protein level" = sprintf("Protein level\n(KW FDR = %s, rho = %s)", kw_prot_str, rho_prot_str)
    )

    n_counts <- df_s %>%
      dplyr::group_by(modality, gistic_label) %>%
      dplyr::summarise(
        n_obs = dplyr::n(),
        y_pos = min(df_s$expr_zscore, na.rm = TRUE) - 0.35,
        .groups = "drop"
      )

    p_box <- ggplot2::ggplot(
      df_s,
      ggplot2::aes(x = gistic_label, y = expr_zscore, fill = gistic_label)
    ) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey60", linewidth = 0.4) +
      ggplot2::geom_jitter(width = 0.18, alpha = 0.22, size = 0.85, color = "grey30",
                           show.legend = FALSE) +
      ggplot2::geom_boxplot(width = 0.56, outlier.shape = NA, alpha = 0.85,
                            color = "black", linewidth = 0.45, show.legend = FALSE) +
      ggplot2::geom_text(
        data        = n_counts,
        ggplot2::aes(x = gistic_label, y = y_pos, label = paste0("n=", n_obs)),
        inherit.aes = FALSE,
        size        = 2.6,
        color       = "grey25"
      ) +
      ggplot2::facet_wrap(
        ~ modality,
        ncol     = 2L,
        labeller = ggplot2::as_labeller(facet_labels)
      ) +
      ggplot2::scale_fill_manual(values = gistic_box_colors, drop = FALSE) +
      ggplot2::scale_x_discrete(drop = FALSE) +
      ggplot2::labs(
        x       = "GISTIC2 Copy Number State",
        y       = "Within-Cohort Standardized Level (z-score)",
        title   = sprintf("%s Downstream mRNA & Protein Dosage Across GISTIC2 States (Pan-CPTAC)", sub),
        caption = "Pooled across CPTAC cohorts (n >= 10 per cohort) using within-cohort z-scored log2 levels; KW FDR: BH-adjusted Kruskal-Wallis FDR."
      ) +
      ggplot2::theme_classic(base_size = 11.5) +
      ggplot2::theme(
        strip.background = ggplot2::element_rect(fill = "grey94", color = "grey55", linewidth = 0.45),
        strip.text       = ggplot2::element_text(size = 10, face = "bold"),
        axis.text.x      = ggplot2::element_text(size = 9, color = "black"),
        axis.text.y      = ggplot2::element_text(size = 9.5, color = "black"),
        axis.title       = ggplot2::element_text(size = 10.5, face = "bold"),
        plot.title       = ggplot2::element_text(size = 12, face = "bold", hjust = 0.5,
                                                 margin = ggplot2::margin(b = 8)),
        plot.caption     = ggplot2::element_text(size = 8.2, hjust = 1, color = "grey30"),
        panel.spacing    = grid::unit(1.0, "lines"),
        plot.background  = ggplot2::element_rect(fill = "white", colour = NA),
        panel.background = ggplot2::element_rect(fill = "white", colour = NA),
        plot.margin      = ggplot2::margin(10, 12, 10, 10)
      )

    save_plot_pair(
      p_box,
      out_base = file.path(DIR_DOSAGE_IND, paste0("CPTAC_GISTIC2_dosage_boxplot_", sub)),
      width    = 10,
      height   = 4
    )
  }

  # Combined 10-subunit RNA vs Protein GISTIC2 boxplot
  p_box_all <- ggplot2::ggplot(
    pan_box_df,
    ggplot2::aes(x = gistic_label, y = expr_zscore, fill = modality)
  ) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey65", linewidth = 0.35) +
    ggplot2::geom_boxplot(
      position      = ggplot2::position_dodge(width = 0.76),
      width         = 0.64,
      outlier.size  = 0.5,
      outlier.alpha = 0.25,
      alpha         = 0.88,
      color         = "black",
      linewidth     = 0.35
    ) +
    ggplot2::facet_wrap(~ subunit, nrow = 2L, ncol = 5L) +
    ggplot2::scale_fill_manual(
      values = c("RNA level" = "#E69F00", "Protein level" = "#56B4E9"),
      name   = "Expression Layer"
    ) +
    ggplot2::scale_x_discrete(drop = FALSE) +
    ggplot2::coord_cartesian(ylim = c(-3.5, 4.0)) +
    ggplot2::labs(
      x       = "GISTIC2 Copy Number State",
      y       = "Within-Cohort Standardized Level (z-score)",
      title   = "Pan-CPTAC Downstream mRNA and Protein Dosage Across GISTIC2 States (All 10 CSN Subunits)",
      caption = "Pooled across 10 CPTAC cohorts; y-axis displayed on [-3.5, 4.0] z-score range without dropping data from boxplot quartiles."
    ) +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(
      strip.background = ggplot2::element_rect(fill = "grey94", color = "grey55", linewidth = 0.4),
      strip.text       = ggplot2::element_text(size = 10.5, face = "bold"),
      axis.text.x      = ggplot2::element_text(size = 7.5, color = "black"),
      axis.text.y      = ggplot2::element_text(size = 8.5, color = "black"),
      axis.title       = ggplot2::element_text(size = 11, face = "bold"),
      plot.title       = ggplot2::element_text(size = 13, face = "bold", hjust = 0.5,
                                               margin = ggplot2::margin(b = 8)),
      plot.caption     = ggplot2::element_text(size = 8.5, hjust = 1, color = "grey30"),
      legend.position  = "bottom",
      legend.title     = ggplot2::element_text(size = 10, face = "bold"),
      legend.text      = ggplot2::element_text(size = 9.5),
      panel.spacing    = grid::unit(0.75, "lines"),
      plot.background  = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin      = ggplot2::margin(10, 12, 10, 10)
    )

  save_plot_pair(
    p_box_all,
    out_base = file.path(DIR_DOSAGE_COMB, "CPTAC_GISTIC2_dosage_boxplot_ALL_10_subunits"),
    width    = 17.5,
    height   = 8.2
  )

  message("  Saved pan-cancer GISTIC2 dosage boxplots.")
}

# ==============================================================================
# Section 10: Export Master CSV & Excel Tables and Reproducibility Record
# ==============================================================================

message("\n[Export] Writing summary CSV tables and multi-sheet Excel workbook ...")

data.table::fwrite(
  cbio_summary_df,
  file.path(DIR_TABLES, "CSN_cBioPortal_style_alteration_summary.csv")
)
data.table::fwrite(
  gistic_summary_df,
  file.path(DIR_TABLES, "CSN_GISTIC2_SCNV_proportion_summary.csv")
)
data.table::fwrite(
  corr_df,
  file.path(DIR_TABLES, "CSN_SCNV_RNA_protein_correlation_results.csv")
)
data.table::fwrite(
  corr_pancancer_summary,
  file.path(DIR_TABLES, "CSN_SCNV_RNA_protein_correlation_pancancer_summary.csv")
)
data.table::fwrite(
  dosage_tests_df,
  file.path(DIR_TABLES, "CSN_GISTIC2_dosage_expression_tests.csv")
)
data.table::fwrite(
  cov_imp_log_df,
  file.path(DIR_TABLES, "CSN_SCNV_covariate_imputation_log.csv")
)

# Multi-sheet formatted Excel master workbook
wb <- openxlsx::createWorkbook()
header_style <- openxlsx::createStyle(
  textDecoration = "bold",
  fgFill         = "#E8EEF5",
  border         = "Bottom",
  halign         = "center"
)

excel_sheets <- list(
  cBioPortal_Alterations   = cbio_summary_df,
  GISTIC2_SCNV_Proportions = gistic_summary_df,
  SCNV_Expr_Correlations   = corr_df,
  Corr_PanCancer_Summary   = corr_pancancer_summary,
  GISTIC2_Dosage_Tests     = dosage_tests_df,
  Covariate_Imputation_Log = cov_imp_log_df
)

for (sheet_nm in names(excel_sheets)) {
  df_sheet <- excel_sheets[[sheet_nm]]
  openxlsx::addWorksheet(wb, sheetName = sheet_nm)
  openxlsx::writeData(
    wb,
    sheet       = sheet_nm,
    x           = df_sheet,
    headerStyle = header_style
  )
  openxlsx::freezePane(wb, sheet = sheet_nm, firstRow = TRUE)
  if (nrow(df_sheet) > 0L && ncol(df_sheet) > 0L) {
    openxlsx::setColWidths(
      wb,
      sheet  = sheet_nm,
      cols   = seq_len(ncol(df_sheet)),
      widths = "auto"
    )
  }
}

openxlsx::saveWorkbook(
  wb,
  file      = file.path(DIR_TABLES, "CSN_SCNV_analysis_master_summary.xlsx"),
  overwrite = TRUE
)

# Reproducibility record
writeLines(
  c(
    paste("Run date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste("Project root:", BASE_DIR),
    paste("Output directory:", OUT_ROOT),
    paste("Datasets:", paste(DATASETS, collapse = ", ")),
    paste("CSN subunits:", paste(CSN_SUBUNITS, collapse = ", ")),
    paste("Covariates (primary CovariateAdj):", "Sex (mode-imputed, dropped if single-sex), Age (median-imputed), WES_purity (median-imputed)"),
    paste("Include RNA-seq gene fusions (SV):", INCLUDE_GENE_FUSIONS,
          "| Confidence:", paste(FUSION_CONFIDENCE_KEEP, collapse = ","),
          "| Exclude read-through:", EXCLUDE_READTHROUGH_SV),
    paste("Primary BH FDR scope:", FDR_SCOPE),
    sprintf("Minimum complete-case tumors for correlation: %d | Bold border cutoff: BH FDR < %.2g | -log10(FDR) size cap: %g | DPI: %d",
            MIN_SAMPLES_CORR, FDR_SIG_CUTOFF, NEG_LOG10_FDR_CAP, OUT_DPI),
    "",
    utils::capture.output(utils::sessionInfo())
  ),
  file.path(OUT_ROOT, "sessionInfo.txt")
)

message("\n======================================================================")
message("  All CPTAC CSN SCNV alteration & expression correlation outputs saved to:")
message("  ", OUT_ROOT)
message("======================================================================")
