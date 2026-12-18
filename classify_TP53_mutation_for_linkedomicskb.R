################################################################################
# Binary TP53 Somatic Mutation Classification (CPTAC)
#
# Input : Per-cohort WES somatic mutation MAF files across 10 CPTAC tumor cohorts.
# Method: Classify tumors as TP53_MUT (>= 1 non-synonymous coding, canonical splice-site, or exon-end splice-donor synonymous variant) vs TP53_WT.
# Output: Per-cohort and combined TP53 classification CSV/XLSX tables and variant summary.
################################################################################

# ==============================================================================
# Section 1: Setup and Configuration
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(openxlsx)
})

#' Resolve project root directory portably across macOS, Windows, and Linux
resolve_base_path <- function() {
  sentinel <- file.path("BRCA", "BRCA_somatic_mutation.maf")

  # 1. Current working directory (e.g., opened via .Rproj or setwd())
  if (file.exists(file.path(getwd(), sentinel))) {
    return(normalizePath(getwd(), winslash = "/"))
  }

  # 2. Script directory when invoked via `Rscript classify_TP53_mutation_...R`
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
    "Could not locate CPTAC MAF directories relative to current working ",
    "directory (", getwd(), "). Please open CSN_CPTAC_linkedomicskb.Rproj ",
    "or setwd() to the project root before running this script."
  )
}

base_path <- resolve_base_path()

# All 10 CPTAC cohorts in LinkedOmicsKB
cancer_types <- c("BRCA", "CCRCC", "COAD", "GBM", "HNSCC",
                  "LSCC", "LUAD", "OV", "PDAC", "UCEC")

# Cohorts excluded from TP53-stratified models (< 10 MUT or WT samples)
cohorts_excluded_from_stratification <- c("CCRCC", "LSCC", "OV")

# Standard non-synonymous coding and canonical splice-site MAF categories
qualifying_variant_classes <- c(
  "Missense_Mutation",
  "Nonsense_Mutation",
  "Splice_Site",
  "Translation_Start_Site",
  "Nonstop_Mutation",
  "Frame_Shift_Del",
  "Frame_Shift_Ins",
  "In_Frame_Del",
  "In_Frame_Ins"
)

# Canonical exon-end (-1 donor) splice-disrupting synonymous TP53 mutations (c.375G>A/C/T, c.672G>A)
CANONICAL_SPLICE_SYN_CDNA_REGEX <- "(^|[:;,\\s])c\\.(G?375[ACT]|375G>[ACT]|G?672A|672G>A)($|[:;,\\s])"
CANONICAL_SPLICE_SYN_PROT_REGEX <- "(^|[:;,\\s])p\\.(T125T|E224E)($|[:;,\\s])"

# Validate input MAF existence upfront
maf_paths <- setNames(
  file.path(base_path, cancer_types, paste0(cancer_types, "_somatic_mutation.maf")),
  cancer_types
)
missing_mafs <- maf_paths[!file.exists(maf_paths)]
if (length(missing_mafs) > 0) {
  stop("Missing MAF file(s):\n  ", paste(missing_mafs, collapse = "\n  "))
}

# Create output directory
output_dir <- file.path(base_path, "TP53_mutation_classification")
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

cat("=== Binary TP53 Somatic Mutation Classification Pipeline ===\n")
cat("Project root:    ", base_path, "\n")
cat("Output directory:", output_dir, "\n\n")

# ==============================================================================
# Section 2: Helper Functions
# ==============================================================================

#' Clean missing/placeholder MAF string fields to NA_character_
clean_maf_field <- function(x) {
  x <- trimws(as.character(x))
  x[is.na(x) | x == "" | x == "." | x == "NA"] <- NA_character_
  x
}

#' Extract regex match from RefGene annotation strings
extract_refgene_token <- function(text_vec, pattern) {
  vapply(text_vec, function(s) {
    if (is.na(s)) return(NA_character_)
    m <- regmatches(s, regexpr(pattern, s, perl = TRUE))
    if (length(m) == 0 || !nzchar(m)) NA_character_ else m
  }, character(1), USE.NAMES = FALSE)
}

#' Identify canonical exon-end (-1 donor) splice-disrupting synonymous TP53 mutations
is_canonical_splice_synonymous_tp53 <- function(variant_class,
                                                transcript_label = NULL,
                                                protein_label    = NULL,
                                                aachange_refgene = NULL) {
  vc <- clean_maf_field(variant_class)
  n  <- length(vc)
  is_syn_class <- !is.na(vc) & (vc %in% c("Silent", "Unknown"))

  match_regex <- function(x, pat) {
    if (is.null(x)) return(rep(FALSE, n))
    x_clean <- clean_maf_field(x)
    !is.na(x_clean) & grepl(pat, x_clean, perl = TRUE)
  }

  hit_cdna <- match_regex(transcript_label, CANONICAL_SPLICE_SYN_CDNA_REGEX) |
    match_regex(aachange_refgene, CANONICAL_SPLICE_SYN_CDNA_REGEX)
  hit_prot <- match_regex(protein_label, CANONICAL_SPLICE_SYN_PROT_REGEX) |
    match_regex(aachange_refgene, CANONICAL_SPLICE_SYN_PROT_REGEX)

  is_syn_class & (hit_cdna | hit_prot)
}

#' Determine whether each TP53 MAF row qualifies for TP53_MUT
is_qualifying_tp53_mutation <- function(variant_class,
                                        exonic_func,
                                        transcript_label = NULL,
                                        protein_label    = NULL,
                                        aachange_refgene = NULL) {
  vc <- clean_maf_field(variant_class)
  ef <- tolower(clean_maf_field(exonic_func))

  is_standard_nonsyn <- !is.na(vc) & (vc %in% qualifying_variant_classes)

  # Include exonic non-synonymous MNPs tagged as Unknown
  is_nonsyn_mnp <- !is.na(vc) & (vc == "Unknown") &
    !is.na(ef) & ef != "synonymous snv"

  # Include canonical exon-end splice-disrupting synonymous TP53 mutations
  is_splice_syn <- is_canonical_splice_synonymous_tp53(
    variant_class    = vc,
    transcript_label = transcript_label,
    protein_label    = protein_label,
    aachange_refgene = aachange_refgene
  )

  is_standard_nonsyn | is_nonsyn_mnp | is_splice_syn
}

#' Annotate cleaned transcript and protein labels for TP53 MAF records
prepare_tp53_records <- function(df) {
  if (nrow(df) == 0) {
    df$TumorVAF_num         <- numeric(0)
    df$transcript_label     <- character(0)
    df$protein_label        <- character(0)
    df$is_splice_synonymous <- logical(0)
    df$is_qualifying        <- logical(0)
    return(df)
  }

  df$Variant_Classification <- clean_maf_field(df$Variant_Classification)
  df$Variant_Type           <- clean_maf_field(df$Variant_Type)
  df$ExonicFunc.refGene     <- clean_maf_field(df$ExonicFunc.refGene)
  df$txChange               <- clean_maf_field(df$txChange)
  df$aaChange               <- clean_maf_field(df$aaChange)
  df$AAChange.refGene       <- clean_maf_field(df$AAChange.refGene)
  df$GeneDetail.refGene     <- clean_maf_field(df$GeneDetail.refGene)
  df$TumorVAF_num           <- suppressWarnings(as.numeric(df$TumorVAF))

  # Fallback cDNA change from AAChange.refGene or GeneDetail.refGene
  tx_from_aa <- extract_refgene_token(df$AAChange.refGene, "c\\.[^:,;]+")
  tx_from_gd <- extract_refgene_token(df$GeneDetail.refGene, "c\\.[^:,;]+")
  genomic_id <- paste0(df$Chromosome, ":", df$Start_Position, "_",
                       df$Reference_Allele, ">", df$Tumor_Seq_Allele2)

  df$transcript_label <- ifelse(
    !is.na(df$txChange), df$txChange,
    ifelse(!is.na(tx_from_aa), tx_from_aa,
           ifelse(!is.na(tx_from_gd), tx_from_gd, genomic_id))
  )

  # Fallback protein change from AAChange.refGene or splice cDNA/genomic label
  aa_from_refgene <- extract_refgene_token(df$AAChange.refGene, "p\\.[^:,;]+")
  df$protein_label <- ifelse(
    !is.na(df$aaChange), df$aaChange,
    ifelse(!is.na(aa_from_refgene), aa_from_refgene,
           ifelse(df$Variant_Classification == "Splice_Site",
                  paste0("splice:", df$transcript_label),
                  "[Not Available]"))
  )

  df$is_splice_synonymous <- is_canonical_splice_synonymous_tp53(
    variant_class    = df$Variant_Classification,
    transcript_label = df$transcript_label,
    protein_label    = df$protein_label,
    aachange_refgene = df$AAChange.refGene
  )

  df$is_qualifying <- is_qualifying_tp53_mutation(
    variant_class    = df$Variant_Classification,
    exonic_func      = df$ExonicFunc.refGene,
    transcript_label = df$transcript_label,
    protein_label    = df$protein_label,
    aachange_refgene = df$AAChange.refGene
  )

  df
}

# ==============================================================================
# Section 3: Main Processing Loop Across 10 CPTAC Cohorts
# ==============================================================================

required_maf_cols <- c(
  "Hugo_Symbol", "Tumor_Sample_Barcode", "Chromosome", "Start_Position",
  "End_Position", "Reference_Allele", "Tumor_Seq_Allele2",
  "Variant_Classification", "Variant_Type", "ExonicFunc.refGene",
  "txChange", "aaChange", "GeneDetail.refGene", "AAChange.refGene", "TumorVAF"
)

all_sample_results  <- list()
all_qualifying_muts <- list()

for (ds_cancer in cancer_types) {
  cat("Processing cohort:", ds_cancer, "\n")

  mut_file <- maf_paths[[ds_cancer]]
  mut_df <- read.delim(
    mut_file,
    comment.char = "#",
    stringsAsFactors = FALSE,
    sep = "\t",
    check.names = FALSE
  )

  missing_cols <- setdiff(required_maf_cols, colnames(mut_df))
  if (length(missing_cols) > 0) {
    stop("Cohort ", ds_cancer, " MAF is missing required column(s): ",
         paste(missing_cols, collapse = ", "))
  }

  # Preserve exact sample universe and ordering from the cohort MAF
  all_samples <- unique(as.character(mut_df$Tumor_Sample_Barcode))
  cat("  Sequenced tumor samples (from MAF):", length(all_samples), "\n")

  # Extract and deduplicate TP53 somatic records
  tp53_raw <- mut_df %>%
    dplyr::filter(Hugo_Symbol == "TP53") %>%
    dplyr::select(dplyr::all_of(required_maf_cols)) %>%
    dplyr::distinct(
      Tumor_Sample_Barcode, Chromosome, Start_Position, End_Position,
      Reference_Allele, Tumor_Seq_Allele2, Variant_Classification,
      aaChange, .keep_all = TRUE
    )

  tp53_records <- prepare_tp53_records(tp53_raw)
  n_splice_syn_calls <- sum(tp53_records$is_splice_synonymous, na.rm = TRUE)
  cat("  Total unique TP53 variant calls:   ", nrow(tp53_records), "\n")
  if (n_splice_syn_calls > 0L) {
    cat("  Canonical splice-donor synonymous calls rescued (c.375G>*/c.672G>A):",
        n_splice_syn_calls, "\n")
  }

  if (nrow(tp53_records) > 0) {
    qual_df <- tp53_records %>%
      dplyr::filter(is_qualifying) %>%
      dplyr::mutate(cancer_type = ds_cancer)
    if (nrow(qual_df) > 0) {
      all_qualifying_muts[[ds_cancer]] <- qual_df
    }
  }

  # Classify each sequenced tumor sample
  sample_rows <- vector("list", length(all_samples))

  for (idx in seq_along(all_samples)) {
    sid <- all_samples[idx]

    if (nrow(tp53_records) == 0) {
      s_rows <- tp53_records
    } else {
      s_rows <- tp53_records[tp53_records$Tumor_Sample_Barcode == sid, , drop = FALSE]
    }

    qual_rows    <- s_rows[s_rows$is_qualifying, , drop = FALSE]
    nonqual_rows <- s_rows[!s_rows$is_qualifying, , drop = FALSE]

    # Record any excluded Silent / Intron / synonymous MNP variants transparently
    excluded_note <- if (nrow(nonqual_rows) > 0) {
      paste(
        paste0(
          nonqual_rows$Variant_Classification,
          ifelse(!is.na(nonqual_rows$ExonicFunc.refGene),
                 paste0("(", nonqual_rows$ExonicFunc.refGene, ")"), ""),
          ":", nonqual_rows$transcript_label,
          ifelse(!is.na(nonqual_rows$protein_label) &
                   nonqual_rows$protein_label != "[Not Available]",
                 paste0(":", nonqual_rows$protein_label), "")
        ),
        collapse = "; "
      )
    } else {
      NA_character_
    }

    if (nrow(qual_rows) == 0) {
      # TP53_WT: no qualifying non-synonymous / splice-site TP53 mutation
      sample_rows[[idx]] <- data.frame(
        sample_id                       = sid,
        cancer_type                     = ds_cancer,
        tp53_status                     = "TP53_WT",
        wt                              = 1L,
        mt                              = 0L,
        n_tp53_mutations                = 0L,
        protein_change                  = NA_character_,
        transcript_change               = NA_character_,
        variant_classification          = NA_character_,
        exonic_function                 = NA_character_,
        max_tumor_vaf                   = NA_real_,
        excluded_silent_intron_variants = excluded_note,
        stringsAsFactors                = FALSE
      )
    } else {
      # Order multiple TP53 mutations by descending TumorVAF then genomic coordinate
      ord <- order(
        ifelse(is.na(qual_rows$TumorVAF_num), Inf, -qual_rows$TumorVAF_num),
        qual_rows$Start_Position
      )
      qual_rows <- qual_rows[ord, , drop = FALSE]

      max_vaf <- if (all(is.na(qual_rows$TumorVAF_num))) {
        NA_real_
      } else {
        round(max(qual_rows$TumorVAF_num, na.rm = TRUE), 4)
      }

      ef_vec <- ifelse(
        qual_rows$is_splice_synonymous,
        "synonymous SNV (canonical exon-end splice donor)",
        ifelse(is.na(qual_rows$ExonicFunc.refGene),
               qual_rows$Variant_Classification,
               qual_rows$ExonicFunc.refGene)
      )

      sample_rows[[idx]] <- data.frame(
        sample_id                       = sid,
        cancer_type                     = ds_cancer,
        tp53_status                     = "TP53_MUT",
        wt                              = 0L,
        mt                              = 1L,
        n_tp53_mutations                = nrow(qual_rows),
        protein_change                  = paste(qual_rows$protein_label, collapse = "; "),
        transcript_change               = paste(qual_rows$transcript_label, collapse = "; "),
        variant_classification          = paste(qual_rows$Variant_Classification, collapse = "; "),
        exonic_function                 = paste(ef_vec, collapse = "; "),
        max_tumor_vaf                   = max_vaf,
        excluded_silent_intron_variants = excluded_note,
        stringsAsFactors                = FALSE
      )
    }
  }

  sample_results <- dplyr::bind_rows(sample_rows)

  # Strict invariant checks
  stopifnot(
    nrow(sample_results) == length(all_samples),
    !anyDuplicated(sample_results$sample_id),
    !anyNA(sample_results$wt),
    !anyNA(sample_results$mt),
    all(sample_results$wt %in% c(0L, 1L)),
    all(sample_results$mt %in% c(0L, 1L)),
    all(sample_results$wt + sample_results$mt == 1L)
  )

  n_total <- nrow(sample_results)
  n_wt    <- sum(sample_results$wt == 1L)
  n_mt    <- sum(sample_results$mt == 1L)

  cat(sprintf(
    "  Classification: Total=%d | TP53_WT=%d (%.1f%%) | TP53_MUT=%d (%.1f%%)\n\n",
    n_total, n_wt, n_wt / n_total * 100, n_mt, n_mt / n_total * 100
  ))

  # Save per-cohort CSV (consumed directly by downstream CSN analysis scripts)
  cohort_csv <- file.path(output_dir, paste0(ds_cancer, "_TP53_classification.csv"))
  write.csv(sample_results, cohort_csv, row.names = FALSE)

  all_sample_results[[ds_cancer]] <- sample_results
}

# ==============================================================================
# Section 4: Combined Sample-Level Outputs (CSV & XLSX)
# ==============================================================================

cat("Generating combined sample-level classification files...\n")

combined_results <- dplyr::bind_rows(all_sample_results)

combined_csv <- file.path(output_dir, "all_CPTAC_TP53_classification.csv")
write.csv(combined_results, combined_csv, row.names = FALSE)
cat("  Saved:", combined_csv, "\n")

header_style <- createStyle(
  textDecoration = "bold",
  halign         = "center",
  border         = "bottom",
  fgFill         = "#4472C4",
  fontColour     = "white"
)

xlsx_file <- file.path(output_dir, "all_CPTAC_TP53_classification.xlsx")
wb <- createWorkbook()
addWorksheet(wb, "TP53_Classification")
writeData(wb, "TP53_Classification", combined_results)
addStyle(wb, "TP53_Classification", header_style,
         rows = 1, cols = seq_len(ncol(combined_results)), gridExpand = TRUE)
setColWidths(wb, "TP53_Classification",
             cols = seq_len(ncol(combined_results)), widths = "auto")
saveWorkbook(wb, xlsx_file, overwrite = TRUE)
cat("  Saved:", xlsx_file, "\n")

# ==============================================================================
# Section 5: Cohort-Level Summary Statistics (CSV & XLSX)
# ==============================================================================

cat("\nGenerating cohort-level summary statistics...\n")

summary_by_cohort <- combined_results %>%
  dplyr::mutate(cancer_type = factor(cancer_type, levels = cancer_types)) %>%
  dplyr::group_by(cancer_type) %>%
  dplyr::summarise(
    total_samples                  = dplyr::n(),
    TP53_WT_count                  = sum(wt == 1L),
    TP53_WT_pct                    = round(sum(wt == 1L) / dplyr::n() * 100, 1),
    TP53_MUT_count                 = sum(mt == 1L),
    TP53_MUT_pct                   = round(sum(mt == 1L) / dplyr::n() * 100, 1),
    multi_hit_TP53_MUT_count       = sum(mt == 1L & n_tp53_mutations > 1L),
    splice_donor_syn_rescued_count = sum(
      mt == 1L & grepl("canonical exon-end splice donor", exonic_function, fixed = TRUE)
    ),
    silent_or_intron_only_WT_count = sum(wt == 1L & !is.na(excluded_silent_intron_variants)),
    included_in_TP53_stratification = ifelse(
      as.character(dplyr::first(cancer_type)) %in% cohorts_excluded_from_stratification, "No", "Yes"
    ),
    .groups = "drop"
  ) %>%
  dplyr::mutate(cancer_type = as.character(cancer_type))

total_row <- combined_results %>%
  dplyr::summarise(
    cancer_type                    = "TOTAL",
    total_samples                  = dplyr::n(),
    TP53_WT_count                  = sum(wt == 1L),
    TP53_WT_pct                    = round(sum(wt == 1L) / dplyr::n() * 100, 1),
    TP53_MUT_count                 = sum(mt == 1L),
    TP53_MUT_pct                   = round(sum(mt == 1L) / dplyr::n() * 100, 1),
    multi_hit_TP53_MUT_count       = sum(mt == 1L & n_tp53_mutations > 1L),
    splice_donor_syn_rescued_count = sum(
      mt == 1L & grepl("canonical exon-end splice donor", exonic_function, fixed = TRUE)
    ),
    silent_or_intron_only_WT_count = sum(wt == 1L & !is.na(excluded_silent_intron_variants)),
    included_in_TP53_stratification = sprintf(
      "%d of %d cohorts",
      length(setdiff(cancer_types, cohorts_excluded_from_stratification)),
      length(cancer_types)
    )
  )

summary_stats <- dplyr::bind_rows(summary_by_cohort, total_row)

summary_csv <- file.path(output_dir, "TP53_classification_summary.csv")
write.csv(summary_stats, summary_csv, row.names = FALSE)
cat("  Saved:", summary_csv, "\n")

summary_xlsx <- file.path(output_dir, "TP53_classification_summary.xlsx")
wb_sum <- createWorkbook()
addWorksheet(wb_sum, "Summary")
writeData(wb_sum, "Summary", summary_stats)
addStyle(wb_sum, "Summary", header_style,
         rows = 1, cols = seq_len(ncol(summary_stats)), gridExpand = TRUE)

total_style <- createStyle(textDecoration = "bold", fgFill = "#E2EFDA")
addStyle(wb_sum, "Summary", total_style,
         rows = nrow(summary_stats) + 1,
         cols = seq_len(ncol(summary_stats)), gridExpand = TRUE)
setColWidths(wb_sum, "Summary",
             cols = seq_len(ncol(summary_stats)), widths = "auto")
saveWorkbook(wb_sum, summary_xlsx, overwrite = TRUE)
cat("  Saved:", summary_xlsx, "\n\n")

cat("=== TP53 Binary Classification Summary ===\n\n")
print(as.data.frame(summary_stats), row.names = FALSE)

# ==============================================================================
# Section 6: Qualifying Variant-Level Frequency Report
# ==============================================================================

cat("\nGenerating qualifying TP53 variant frequency report...\n")

combined_qualifying_muts <- dplyr::bind_rows(all_qualifying_muts)

mutation_detail <- combined_qualifying_muts %>%
  dplyr::mutate(
    exonic_function = ifelse(
      is_splice_synonymous,
      "synonymous SNV (canonical exon-end splice donor)",
      ifelse(is.na(ExonicFunc.refGene),
             Variant_Classification,
             ExonicFunc.refGene)
    )
  ) %>%
  dplyr::group_by(protein_label, transcript_label, Variant_Classification, exonic_function) %>%
  dplyr::summarise(
    n_occurrences = dplyr::n(),
    n_samples     = dplyr::n_distinct(paste(cancer_type, Tumor_Sample_Barcode, sep = "::")),
    cohorts       = paste(sort(unique(cancer_type)), collapse = ", "),
    .groups       = "drop"
  ) %>%
  dplyr::rename(
    protein_change         = protein_label,
    transcript_change      = transcript_label,
    variant_classification = Variant_Classification
  ) %>%
  dplyr::arrange(dplyr::desc(n_samples), protein_change, transcript_change)

mutation_detail_csv <- file.path(output_dir, "TP53_mutation_detail.csv")
write.csv(mutation_detail, mutation_detail_csv, row.names = FALSE)
cat("  Saved:", mutation_detail_csv, "\n")

cat("\nTop 20 most frequent qualifying TP53 variants across CPTAC:\n")
print(head(as.data.frame(mutation_detail), 20), row.names = FALSE)

# ==============================================================================
# Section 7: Reproducibility Record
# ==============================================================================

session_file <- file.path(output_dir, "sessionInfo.txt")
writeLines(
  c(paste("Run date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    "",
    "Input MAF MD5 checksums:",
    paste0("  ", names(maf_paths), ": ", unname(tools::md5sum(maf_paths))),
    "",
    capture.output(sessionInfo())),
  session_file
)
cat("\n  Saved:", session_file, "\n")

cat("\n=== Pipeline Complete ===\n")
cat("All output files saved to:", output_dir, "\n")
