################################################################################
# CSN Subunits Phosphoprotein Abundance Preranked PTM-SEA Pipeline (Per-Dataset)
#
# Description:
#   For each CPTAC cohort, TP53 stratum, and CSN predictor (individual subunits,
#   CSN_SCORE, and resid_*), perform phosphosite-level Set Enrichment Analysis
#   (PTM-SEA) against human phosphorylation signatures in PTMsigDB v2.0.0 using
#   limma moderated t-statistics from
#   CSN_subunits_phosphoprotein_abundance_limma_DPS.R.
#
# Methodological Specifications:
#   1. PTMsigDB v2.0.0 curation & 15-mer flanking indexing:
#      Explicitly reads the "human" sheet of data_PTMsigDB_all_sites_v2.0.0.xlsx
#      and filters strictly to phosphorylation sites (`site.ptm == "p"`,
#      valid 15-mer flanking sequence, and direction in {"u", "d"}), excluding
#      all non-phosphorylation PTMs (acetylation, methylation, ubiquitination,
#      glycosylation, and malformed entries). Following Broad's official
#      flanking-sequence PTMsigDB representation (Krug et al., 2019, MCP),
#      signatures are indexed directly by 15-mer flanking sequence rather than
#      mapping flanking sequences to single gene_site strings, preventing
#      paralog collisions (1,745 shared 15-mers in PTMsigDB) and preserving the
#      full measured phosphoproteome background universe.
#   2. Outcome-independent deduplication of duplicate 15-mers:
#      Rows flagged `is_predictor == TRUE` are excluded. When multiple CPTAC
#      phosphopeptide rows share the same 15-mer flanking sequence (e.g.,
#      differing phosphorylation multiplicity or identical paralog peptides),
#      a single representative row is selected strictly by outcome-independent
#      criteria: highest per-site non-missing sample count (`n_samples`), then
#      highest mean signal (`AveExpr`), then deterministic `phospho_site_id`
#      order (never max |t_statistic|).
#   3. Unbiased Krug et al. (2019) PTM-SEA on the original N-site universe:
#      Instead of doubling the ranked vector with sign-flipped duplicates
#      `c(t, -t)` (which distorts competitive null distributions whenever global
#      mean(t) != 0 and violates sampling without replacement), all signatures
#      are scored on the ORIGINAL N-site ranked vector `stats_vec`:
#      - Unidirectional 'u'-only signatures (including 100% of KINASE-PSP and
#        KINASE-iKiP): standard two-sided multilevel fgsea (`scoreType = "std"`,
#        `nPermSimple = GSEA_NPERM`, `eps = GSEA_EPS`, deterministic
#        `SerialParam(RNGseed = GSEA_SEED)`).
#      - Unidirectional 'd'-only signatures: standard two-sided multilevel fgsea
#        on `stats_vec` with negated ES and NES (positive NES = concordant
#        downregulation of 'd'-sites).
#      - Bi-directional ('u' and 'd') signatures: exact Krug et al. (2019)
#        signed enrichment score `ES = ES(S_u) - ES(S_d)` evaluated against a
#        deterministic competitive permutation null drawing disjoint `|S_u|`
#        and `|S_d|` index sets without replacement from `1..N`, with adaptive
#        two-stage refinement (`GSEA_BIDIR_NPERM_INIT` -> `GSEA_BIDIR_NPERM_MAX`)
#        for tail precision, standard sign-specific NES normalization, and
#        conditional two-sided permutation p-values.
#      Benjamini-Hochberg FDR (`padj`) is computed jointly across ALL tested
#      PTMsigDB signatures per (dataset, stratum, predictor).
#   4. Downstream meta-analysis compatibility:
#      Propagates cohort predictor sample size (`n_samples`) into all outputs
#      so CSN_subunits_phosphoprotein_abundance_GSEA_meta.R performs exact
#      sample-size-weighted Liptak-Stouffer meta-analysis (w = sqrt(n_samples)).
#
# References:
#   - Krug K et al. (2019) A Curated Resource for Phosphosite-specific
#     Signature Analysis. Mol Cell Proteomics 18(3):576-593.
#   - Korotkevich G et al. (2021) Fast gene set enrichment analysis. bioRxiv
#     doi:10.1101/060012.
#   - Subramanian A et al. (2005) PNAS 102(43):15545-15550.
#   - Ritchie ME et al. (2015) Nucleic Acids Res 43(7):e47.
################################################################################

# ==============================================================================
# Section 0: Package Verification and Loading
# ==============================================================================

required_cran <- c("data.table", "dplyr", "openxlsx")
required_bioc <- c("fgsea", "BiocParallel")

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
  library(data.table)
  library(dplyr)
  library(openxlsx)
  library(fgsea)
  library(BiocParallel)
})

# ==============================================================================
# Section 1: Portable Path Resolution and Global Configuration
# ==============================================================================

#' Resolve project root directory portably across macOS, Windows, and Linux
resolve_base_path <- function() {
  is_project_root <- function(dir_path) {
    file.exists(file.path(dir_path, "data_PTMsigDB_all_sites_v2.0.0.xlsx")) ||
      dir.exists(file.path(dir_path, "CSN_subunits_phosphoprotein_abundance_limma_DPS")) ||
      file.exists(file.path(dir_path, "CSN_CPTAC_linkedomicskb.Rproj"))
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

BASE_DIR      <- resolve_base_path()
DPS_ROOT      <- file.path(BASE_DIR, "CSN_subunits_phosphoprotein_abundance_limma_DPS")
OUT_ROOT      <- file.path(BASE_DIR, "CSN_subunits_phosphoprotein_abundance_GSEA")
PTMSIGDB_FILE <- file.path(BASE_DIR, "data_PTMsigDB_all_sites_v2.0.0.xlsx")
dir.create(OUT_ROOT, showWarnings = FALSE, recursive = TRUE)

# ---- 1a. User-configurable subset filters ------------------------------------
# Leave as NULL to process all available datasets, strata, and predictors.
DATASETS_TO_RUN <- NULL
STRATA_TO_RUN   <- NULL
SUBUNITS_TO_RUN <- NULL

# ---- 1b. PTM-SEA parameters --------------------------------------------------
GSEA_MIN_SIZE          <- 5L      # minimum overlapping phosphosites per signature
GSEA_MAX_SIZE          <- 500L    # maximum overlapping phosphosites per signature
GSEA_NPERM             <- 10000L  # simple permutation count for multilevel fgsea
GSEA_BIDIR_NPERM_INIT  <- 2000L   # stage-1 permutation count for bi-directional sets
GSEA_BIDIR_NPERM_MAX   <- 20000L  # stage-2 refinement count when tail hits < 25
GSEA_SEED              <- 42L     # deterministic RNG seed
GSEA_EPS               <- 0       # exact adaptive multilevel p-value boundary

# ==============================================================================
# Section 2: Load and Curate PTMsigDB v2.0.0 (Human Phosphorylation Only)
# ==============================================================================

message("\n============================================================")
message("  CSN Subunits Phosphoprotein Abundance Preranked PTM-SEA")
message("  Project root   : ", BASE_DIR)
message("  DPS input root : ", DPS_ROOT)
message("  Output root    : ", OUT_ROOT)
message("  Database       : PTMsigDB v2.0.0 (human, site.ptm == 'p', 15-mer flanking)")
message("  Scoring engine : Unbiased Krug et al. (2019) on original N-site universe")
message("============================================================\n")

#' Read human phosphorylation signatures from PTMsigDB v2.0.0 indexed by 15-mer
read_ptmsigdb_human_phospho <- function(fp) {
  if (!file.exists(fp)) {
    stop("[PTMsigDB] File does not exist: ", fp, call. = FALSE)
  }

  sheets <- openxlsx::getSheetNames(fp)
  if (!("human" %in% sheets)) {
    stop("[PTMsigDB] Expected worksheet 'human' not found in: ", basename(fp), call. = FALSE)
  }

  df <- openxlsx::read.xlsx(fp, sheet = "human")
  req_cols <- c("signature", "site.annotation", "site.flanking", "site.ptm", "site.direction")
  missing_cols <- setdiff(req_cols, names(df))
  if (length(missing_cols) > 0L) {
    stop("[PTMsigDB] Missing required column(s): ", paste(missing_cols, collapse = ", "), call. = FALSE)
  }

  n_raw <- nrow(df)

  sig_clean   <- trimws(as.character(df$signature))
  ptm_clean   <- tolower(trimws(as.character(df$site.ptm)))
  flank_clean <- toupper(trimws(as.character(df$site.flanking)))
  dir_clean   <- tolower(trimws(as.character(df$site.direction)))
  gs_annot    <- toupper(sub(":.*$", "", trimws(as.character(df$site.annotation))))

  # Strictly retain human phosphorylation sites with valid 15-mer flanking and u/d direction
  keep <- !is.na(sig_clean) & nzchar(sig_clean) &
    !is.na(ptm_clean) & (ptm_clean == "p") &
    !is.na(flank_clean) & (nchar(flank_clean) == 15L) &
    !is.na(dir_clean) & (dir_clean %in% c("u", "d"))

  n_dropped <- sum(!keep)
  df_valid <- data.frame(
    signature = sig_clean[keep],
    flanking  = flank_clean[keep],
    direction = dir_clean[keep],
    gene_site = gs_annot[keep],
    stringsAsFactors = FALSE
  )

  # Build human-readable 15-mer -> gene_site(s) annotation map (ONLY for leadingEdge display)
  gs_by_flank <- split(df_valid$gene_site, df_valid$flanking)
  flank_to_label <- vapply(gs_by_flank, function(v) {
    v <- sort(unique(v[!is.na(v) & nzchar(v)]))
    if (length(v) == 0L) return(NA_character_)
    paste(v, collapse = "/")
  }, character(1))

  # Build structured signature list: each entry has disjoint u_sites and d_sites (15-mers)
  sigs <- sort(unique(df_valid$signature))
  sig_split <- split(df_valid, df_valid$signature)
  signatures <- vector("list", length(sigs))
  names(signatures) <- sigs

  n_conflicts <- 0L
  n_u_only    <- 0L
  n_d_only    <- 0L
  n_bidir     <- 0L

  for (sg in sigs) {
    sub_df <- sig_split[[sg]]
    u_set <- unique(sub_df$flanking[sub_df$direction == "u"])
    d_set <- unique(sub_df$flanking[sub_df$direction == "d"])

    # Exclude any 15-mer simultaneously annotated as both 'u' and 'd' in the same signature
    conflict <- intersect(u_set, d_set)
    if (length(conflict) > 0L) {
      n_conflicts <- n_conflicts + length(conflict)
      u_set <- setdiff(u_set, conflict)
      d_set <- setdiff(d_set, conflict)
    }

    if (length(u_set) == 0L && length(d_set) == 0L) next
    if (length(u_set) > 0L && length(d_set) == 0L) n_u_only <- n_u_only + 1L
    if (length(u_set) == 0L && length(d_set) > 0L) n_d_only <- n_d_only + 1L
    if (length(u_set) > 0L && length(d_set) > 0L)  n_bidir  <- n_bidir + 1L

    signatures[[sg]] <- list(u = u_set, d = d_set)
  }
  signatures <- Filter(Negate(is.null), signatures)

  message(sprintf("[PTMsigDB] Loaded human sheet: %d raw rows -> %d valid phospho 15-mer rows (%d non-phospho/invalid dropped)",
                  n_raw, nrow(df_valid), n_dropped))
  message(sprintf("[PTMsigDB] Signatures: %d total | %d u-only | %d d-only | %d bi-directional (u+d)",
                  length(signatures), n_u_only, n_d_only, n_bidir))
  if (n_conflicts > 0L) {
    message(sprintf("[PTMsigDB] Removed %d conflicting (simultaneous u & d) signature-site entries", n_conflicts))
  }
  message(sprintf("[PTMsigDB] Unique 15-mer flanking sequences: %d (paralog-preserving annotation map)\n",
                  length(flank_to_label)))

  list(
    signatures     = signatures,
    flank_to_label = flank_to_label
  )
}

ptmsigdb_data  <- read_ptmsigdb_human_phospho(PTMSIGDB_FILE)
all_gene_sets  <- list(PTMsigDB = ptmsigdb_data$signatures)
flank_to_label <- ptmsigdb_data$flank_to_label

# ==============================================================================
# Section 3: Discover Available Per-Cohort Limma DPS Result Files
# ==============================================================================

dps_files <- list.files(
  DPS_ROOT,
  pattern    = "_limma_DPS_predictor_.*\\.csv$",
  recursive  = TRUE,
  full.names = TRUE
)
dps_files <- dps_files[!grepl("^ALL_datasets_", basename(dps_files))]

if (length(dps_files) == 0L) {
  stop(
    "No per-predictor DPS result files found in: ", DPS_ROOT,
    "\nPlease run CSN_subunits_phosphoprotein_abundance_limma_DPS.R first.",
    call. = FALSE
  )
}

message(sprintf("[Discovery] Found %d per-predictor DPS result files", length(dps_files)))

parse_dps_path <- function(filepath) {
  fname <- tools::file_path_sans_ext(basename(filepath))
  m <- regmatches(
    fname,
    regexec("^(.+?)_(TP53_(?:all|interaction|MUT|WT))_limma_DPS_predictor_(.+)$",
            fname, perl = TRUE)
  )[[1]]
  if (length(m) == 4L) {
    return(data.frame(
      filepath = filepath,
      dataset  = m[2],
      stratum  = m[3],
      subunit  = m[4],
      stringsAsFactors = FALSE
    ))
  }
  NULL
}

file_info_list <- Filter(Negate(is.null), lapply(dps_files, parse_dps_path))
if (length(file_info_list) == 0L) {
  stop("No DPS filenames matched {DS}_{STRATUM}_limma_DPS_predictor_{SUBUNIT}.csv.", call. = FALSE)
}
file_info <- as.data.frame(data.table::rbindlist(file_info_list, use.names = TRUE))
file_info <- file_info[order(file_info$stratum, file_info$dataset, file_info$subunit), ]
rownames(file_info) <- NULL

message(sprintf("[Discovery] Parsed %d valid DPS files across:", nrow(file_info)))
message(sprintf("  Datasets: %s", paste(sort(unique(file_info$dataset)), collapse = ", ")))
message(sprintf("  Strata  : %s", paste(sort(unique(file_info$stratum)), collapse = ", ")))
message(sprintf("  Subunits: %s", paste(sort(unique(file_info$subunit)), collapse = ", ")))

if (!is.null(DATASETS_TO_RUN)) {
  file_info <- file_info[file_info$dataset %in% DATASETS_TO_RUN, , drop = FALSE]
  message(sprintf("[Filter] Datasets restricted to: %s", paste(DATASETS_TO_RUN, collapse = ", ")))
}
if (!is.null(STRATA_TO_RUN)) {
  file_info <- file_info[file_info$stratum %in% STRATA_TO_RUN, , drop = FALSE]
  message(sprintf("[Filter] Strata restricted to: %s", paste(STRATA_TO_RUN, collapse = ", ")))
}
if (!is.null(SUBUNITS_TO_RUN)) {
  file_info <- file_info[file_info$subunit %in% SUBUNITS_TO_RUN, , drop = FALSE]
  message(sprintf("[Filter] Subunits restricted to: %s", paste(SUBUNITS_TO_RUN, collapse = ", ")))
}

if (nrow(file_info) == 0L) {
  stop("No DPS files remain after applying user filters. Check configuration.", call. = FALSE)
}
message(sprintf("\n[After filters] Will process %d DPS files", nrow(file_info)))

# ==============================================================================
# Section 4: Unbiased Krug et al. (2019) PTM-SEA Scoring Helpers
# ==============================================================================

#' Compute exact O(k log k) weighted GSEA enrichment score (gseaParam = 1)
#'
#' For sorted hit indices `idx` (subset of 1..N) on decreasingly sorted stats
#' with absolute weights `abs_stats`, returns ES and optionally peak/trough
#' positions for exact leading-edge extraction.
calc_weighted_es <- function(idx, abs_stats, N, return_details = FALSE) {
  k <- length(idx)
  if (k == 0L || k >= N) {
    if (return_details) {
      return(list(es = 0, top_idx = integer(0), bot_idx = integer(0)))
    }
    return(0)
  }

  idx <- sort.int(idx, method = "quick")
  w   <- abs_stats[idx]
  sw  <- sum(w)
  cw  <- if (sw > 0) cumsum(w) / sw else seq_len(k) / k

  miss_before <- (idx - seq_len(k)) / (N - k)
  top <- cw - miss_before
  bot <- c(0, cw[-k]) - miss_before

  max_pos <- max(0, max(top))
  min_neg <- min(0, min(bot))
  es <- if (max_pos > abs(min_neg)) {
    max_pos
  } else if (abs(min_neg) > max_pos) {
    min_neg
  } else {
    0
  }

  if (!return_details) {
    return(es)
  }

  top_edge <- if (max_pos > 0) idx[seq_len(which.max(top))] else integer(0)
  bot_edge <- if (min_neg < 0) idx[seq.int(which.min(bot), k)] else integer(0)

  list(es = es, top_idx = top_edge, bot_idx = bot_edge)
}

#' Format 15-mer leading-edge sequences with human-readable gene_site labels
format_ptm_leading_edge <- function(flanks, tag, label_map) {
  if (length(flanks) == 0L) return(character(0))
  lbls <- unname(label_map[flanks])
  miss <- is.na(lbls) | !nzchar(lbls)
  lbls[miss] <- flanks[miss]
  paste0(lbls, "(", tag, ")")
}

#' Run exact Krug et al. (2019) bi-directional PTM-SEA on original N-site stats
#'
#' Evaluates `ES_bi = ES(S_u) - ES(S_d)` against disjoint (k_u, k_d) draws
#' without replacement from `1..N`. Caches stage-1 permutation nulls across
#' signatures sharing identical `(k_u, k_d)` sizes and adaptively refines
#' promising tails up to `n_perm_max` permutations.
run_bidirectional_ptmsea <- function(bidir_list, stats_sorted, label_map,
                                     n_perm_init = GSEA_BIDIR_NPERM_INIT,
                                     n_perm_max  = GSEA_BIDIR_NPERM_MAX,
                                     seed        = GSEA_SEED) {
  if (length(bidir_list) == 0L) return(NULL)

  N         <- length(stats_sorted)
  abs_stats <- abs(stats_sorted)
  flk_names <- names(stats_sorted)
  flk_pos   <- setNames(seq_len(N), flk_names)

  # Precompute observed ES, sizes, and leading edges for all bi-directional sets
  n_sigs <- length(bidir_list)
  obs_list <- vector("list", n_sigs)
  names(obs_list) <- names(bidir_list)

  for (sg in names(bidir_list)) {
    iu <- unname(flk_pos[bidir_list[[sg]]$u])
    id <- unname(flk_pos[bidir_list[[sg]]$d])
    iu <- iu[!is.na(iu)]
    id <- id[!is.na(id)]

    det_u <- calc_weighted_es(iu, abs_stats, N, return_details = TRUE)
    det_d <- calc_weighted_es(id, abs_stats, N, return_details = TRUE)
    es_bi <- det_u$es - det_d$es

    # Leading edge: concordant (es_bi >= 0) -> u at top & d at bottom;
    # discordant (es_bi < 0) -> u at bottom & d at top.
    if (es_bi >= 0) {
      le_u <- if (det_u$es > 0) flk_names[det_u$top_idx] else character(0)
      le_d <- if (det_d$es < 0) flk_names[det_d$bot_idx] else character(0)
    } else {
      le_u <- if (det_u$es < 0) flk_names[det_u$bot_idx] else character(0)
      le_d <- if (det_d$es > 0) flk_names[det_d$top_idx] else character(0)
    }
    le_fmt <- c(
      format_ptm_leading_edge(le_u, "up", label_map),
      format_ptm_leading_edge(le_d, "dn", label_map)
    )

    obs_list[[sg]] <- list(
      pathway      = sg,
      ku           = length(iu),
      kd           = length(id),
      size         = length(iu) + length(id),
      es           = es_bi,
      leading_edge = paste(le_fmt, collapse = ";")
    )
  }

  # Helper to draw B disjoint (ku, kd) null ES_bi values
  draw_null_es <- function(ku, kd, B) {
    ktot <- ku + kd
    out  <- numeric(B)
    u_seq <- seq_len(ku)
    d_seq <- seq.int(ku + 1L, ktot)
    for (b in seq_len(B)) {
      draw <- sample.int(N, ktot)
      out[b] <- calc_weighted_es(draw[u_seq], abs_stats, N) -
                calc_weighted_es(draw[d_seq], abs_stats, N)
    }
    out
  }

  # Group signatures by unique (ku, kd) pairs to share stage-1 null distributions
  pair_keys <- vapply(obs_list, function(x) paste(x$ku, x$kd, sep = "_"), character(1))
  uniq_keys <- sort(unique(pair_keys))

  set.seed(as.integer(seed) + 10007L)
  null_cache <- vector("list", length(uniq_keys))
  names(null_cache) <- uniq_keys

  for (pk in uniq_keys) {
    parts <- as.integer(strsplit(pk, "_", fixed = TRUE)[[1]])
    null_cache[[pk]] <- draw_null_es(parts[1], parts[2], n_perm_init)
  }

  # Score each bi-directional signature; refine null to n_perm_max if tail count < 25
  rows_out <- vector("list", n_sigs)
  for (idx_sg in seq_len(n_sigs)) {
    ob <- obs_list[[idx_sg]]
    pk <- pair_keys[idx_sg]
    null_es <- null_cache[[pk]]

    eval_null <- function(es_val, perm_vec) {
      if (es_val > 0) {
        pos_v <- perm_vec[perm_vec >= 0]
        n_pos <- length(pos_v)
        n_ext <- sum(pos_v >= es_val)
        pval  <- if (n_pos > 0L) (1 + n_ext) / (1 + n_pos) else 1
        pos_strict <- perm_vec[perm_vec > 0]
        denom <- if (length(pos_strict) > 0L) mean(pos_strict) else mean(abs(perm_vec))
        nes   <- if (is.finite(denom) && denom > 0) es_val / denom else 0
      } else if (es_val < 0) {
        neg_v <- perm_vec[perm_vec <= 0]
        n_neg <- length(neg_v)
        n_ext <- sum(neg_v <= es_val)
        pval  <- if (n_neg > 0L) (1 + n_ext) / (1 + n_neg) else 1
        neg_strict <- perm_vec[perm_vec < 0]
        denom <- if (length(neg_strict) > 0L) mean(abs(neg_strict)) else mean(abs(perm_vec))
        nes   <- if (is.finite(denom) && denom > 0) es_val / denom else 0
      } else {
        n_ext <- length(perm_vec)
        pval  <- 1
        nes   <- 0
      }
      list(pval = min(1, pval), nes = nes, n_ext = n_ext)
    }

    st1 <- eval_null(ob$es, null_es)
    if (st1$n_ext < 25L && n_perm_max > length(null_es)) {
      extra_B <- n_perm_max - length(null_es)
      extra_null <- draw_null_es(ob$ku, ob$kd, extra_B)
      null_es <- c(null_es, extra_null)
      null_cache[[pk]] <- null_es
      st1 <- eval_null(ob$es, null_es)
    }

    rows_out[[idx_sg]] <- data.frame(
      pathway      = ob$pathway,
      pval         = st1$pval,
      padj         = NA_real_,
      log2err      = NA_real_,
      ES           = ob$es,
      NES          = st1$nes,
      size         = as.integer(ob$size),
      n_up_sites   = as.integer(ob$ku),
      n_down_sites = as.integer(ob$kd),
      scoring_mode = "bidirectional_ud",
      leadingEdge  = ob$leading_edge,
      stringsAsFactors = FALSE
    )
  }

  as.data.frame(data.table::rbindlist(rows_out, use.names = TRUE))
}

#' Run unbiased PTM-SEA on a single ranked 15-mer statistic vector
run_ptmsea_engine <- function(stats_sorted, sig_list, label_map,
                              min_size        = GSEA_MIN_SIZE,
                              max_size        = GSEA_MAX_SIZE,
                              n_perm          = GSEA_NPERM,
                              bidir_perm_init = GSEA_BIDIR_NPERM_INIT,
                              bidir_perm_max  = GSEA_BIDIR_NPERM_MAX,
                              seed            = GSEA_SEED,
                              eps             = GSEA_EPS) {
  universe <- names(stats_sorted)

  u_only_sets <- list()
  d_only_sets <- list()
  bidir_sets  <- list()

  for (sg in names(sig_list)) {
    su <- intersect(sig_list[[sg]]$u, universe)
    sd <- intersect(sig_list[[sg]]$d, universe)
    m  <- length(su) + length(sd)
    if (m < min_size || m > max_size) next

    if (length(su) > 0L && length(sd) == 0L) {
      u_only_sets[[sg]] <- su
    } else if (length(su) == 0L && length(sd) > 0L) {
      d_only_sets[[sg]] <- sd
    } else {
      bidir_sets[[sg]]  <- list(u = su, d = sd)
    }
  }

  res_parts <- list()
  bpparam_serial <- BiocParallel::SerialParam(RNGseed = as.integer(seed))

  # 1. Unidirectional 'u'-only signatures via exact multilevel fgsea
  if (length(u_only_sets) > 0L) {
    set.seed(as.integer(seed))
    fg_u <- fgsea::fgsea(
      pathways    = u_only_sets,
      stats       = stats_sorted,
      scoreType   = "std",
      minSize     = min_size,
      maxSize     = max_size,
      nPermSimple = n_perm,
      eps         = eps,
      BPPARAM     = bpparam_serial
    )
    if (!is.null(fg_u) && nrow(fg_u) > 0L) {
      fg_u <- as.data.frame(fg_u)
      fg_u$n_up_sites   <- as.integer(fg_u$size)
      fg_u$n_down_sites <- 0L
      fg_u$scoring_mode <- "unidirectional_u"
      fg_u$leadingEdge  <- vapply(
        fg_u$leadingEdge,
        function(x) paste(format_ptm_leading_edge(x, "up", label_map), collapse = ";"),
        character(1)
      )
      res_parts[["u"]] <- fg_u
    }
  }

  # 2. Unidirectional 'd'-only signatures via exact multilevel fgsea (ES/NES negated)
  if (length(d_only_sets) > 0L) {
    set.seed(as.integer(seed) + 1L)
    fg_d <- fgsea::fgsea(
      pathways    = d_only_sets,
      stats       = stats_sorted,
      scoreType   = "std",
      minSize     = min_size,
      maxSize     = max_size,
      nPermSimple = n_perm,
      eps         = eps,
      BPPARAM     = BiocParallel::SerialParam(RNGseed = as.integer(seed) + 1L)
    )
    if (!is.null(fg_d) && nrow(fg_d) > 0L) {
      fg_d <- as.data.frame(fg_d)
      # Flip sign: positive NES = concordant downregulation of 'd'-sites
      fg_d$ES           <- -fg_d$ES
      fg_d$NES          <- -fg_d$NES
      fg_d$n_up_sites   <- 0L
      fg_d$n_down_sites <- as.integer(fg_d$size)
      fg_d$scoring_mode <- "unidirectional_d"
      fg_d$leadingEdge  <- vapply(
        fg_d$leadingEdge,
        function(x) paste(format_ptm_leading_edge(x, "dn", label_map), collapse = ";"),
        character(1)
      )
      res_parts[["d"]] <- fg_d
    }
  }

  # 3. Bi-directional ('u' + 'd') signatures via exact Krug et al. (2019) permutation
  if (length(bidir_sets) > 0L) {
    fg_bi <- run_bidirectional_ptmsea(
      bidir_list   = bidir_sets,
      stats_sorted = stats_sorted,
      label_map    = label_map,
      n_perm_init  = bidir_perm_init,
      n_perm_max   = bidir_perm_max,
      seed         = seed
    )
    if (!is.null(fg_bi) && nrow(fg_bi) > 0L) {
      res_parts[["bidir"]] <- fg_bi
    }
  }

  if (length(res_parts) == 0L) return(NULL)

  combined <- as.data.frame(data.table::rbindlist(res_parts, use.names = TRUE, fill = TRUE))

  # Compute joint BH FDR across ALL tested PTMsigDB signatures
  combined$padj <- NA_real_
  fin_p <- is.finite(combined$pval)
  if (any(fin_p)) {
    combined$padj[fin_p] <- stats::p.adjust(combined$pval[fin_p], method = "BH")
  }

  combined
}

# ==============================================================================
# Section 5: Per-Dataset PTM-SEA Worker Function
# ==============================================================================

run_ptmsea_one <- function(dps_filepath, ds_id, stratum, subunit,
                           sig_list, coll_label, label_map) {
  dps_df <- data.table::fread(dps_filepath, header = TRUE)

  # Capture cohort-level sample size for downstream GSEA meta-analysis weighting
  n_samples_cohort <- if ("n_samples_total" %in% names(dps_df)) {
    as.integer(dps_df$n_samples_total[1])
  } else if ("n_samples" %in% names(dps_df)) {
    as.integer(max(dps_df$n_samples, na.rm = TRUE))
  } else {
    NA_integer_
  }

  # Exclude predictor-construct phosphosites
  if ("is_predictor" %in% names(dps_df)) {
    dps_df <- dps_df[is.na(dps_df$is_predictor) | !as.logical(dps_df$is_predictor), ]
  }

  if (!all(c("phospho_site_id", "t_statistic") %in% names(dps_df))) {
    warning(sprintf("[%s|%s|%s] Missing 'phospho_site_id' or 't_statistic'. Skip.",
                    ds_id, stratum, subunit))
    return(NULL)
  }

  # Extract 15-mer flanking sequence (prefer pre-parsed column; else parse field 4)
  if ("flanking_15mer" %in% names(dps_df)) {
    flk <- toupper(trimws(as.character(dps_df$flanking_15mer)))
  } else {
    id_parts <- data.table::tstrsplit(as.character(dps_df$phospho_site_id), "|", fixed = TRUE)
    flk <- if (length(id_parts) >= 4L) toupper(trimws(as.character(id_parts[[4]]))) else rep(NA_character_, nrow(dps_df))
  }
  dps_df$flanking_15mer <- flk

  dps_df <- dps_df[
    !is.na(dps_df$flanking_15mer) &
      nchar(dps_df$flanking_15mer) == 15L &
      is.finite(dps_df$t_statistic),
  ]

  if (nrow(dps_df) < 50L) {
    warning(sprintf("[%s|%s|%s] Only %d valid phosphosites (need >= 50). Skip.",
                    ds_id, stratum, subunit, nrow(dps_df)))
    return(NULL)
  }

  # Outcome-independent deduplication of duplicate 15-mer flanking sequences:
  # Prefer highest per-site non-missing sample count (`n_samples`), then highest
  # mean signal (`AveExpr`), then deterministic `phospho_site_id` order.
  if (anyDuplicated(dps_df$flanking_15mer)) {
    ord_n   <- if ("n_samples" %in% names(dps_df)) -as.numeric(dps_df$n_samples) else rep(0, nrow(dps_df))
    ord_ave <- if ("AveExpr" %in% names(dps_df))   -as.numeric(dps_df$AveExpr)   else rep(0, nrow(dps_df))
    ord_id  <- as.character(dps_df$phospho_site_id)
    ord_n[!is.finite(ord_n)]     <- Inf
    ord_ave[!is.finite(ord_ave)] <- Inf
    dps_df <- dps_df[order(ord_n, ord_ave, ord_id), ]
    dps_df <- dps_df[!duplicated(dps_df$flanking_15mer), ]
  }

  stats_sorted <- setNames(as.numeric(dps_df$t_statistic), as.character(dps_df$flanking_15mer))
  stats_sorted <- sort(stats_sorted, decreasing = TRUE)

  if (length(stats_sorted) < 50L) {
    warning(sprintf("[%s|%s|%s] Too few unique 15-mer phosphosites after dedup: %d. Skip.",
                    ds_id, stratum, subunit, length(stats_sorted)))
    return(NULL)
  }

  n_in_ptm <- sum(names(stats_sorted) %in% names(label_map))
  message(sprintf("    Universe: %d unique 15-mer sites (%d annotated in PTMsigDB, %.1f%%)",
                  length(stats_sorted), n_in_ptm, 100 * n_in_ptm / length(stats_sorted)))

  ptm_res <- run_ptmsea_engine(
    stats_sorted = stats_sorted,
    sig_list     = sig_list,
    label_map    = label_map
  )

  if (is.null(ptm_res) || nrow(ptm_res) == 0L) return(NULL)

  ptm_res$dataset        <- ds_id
  ptm_res$stratum        <- stratum
  ptm_res$csn_subunit    <- subunit
  ptm_res$collection     <- coll_label
  ptm_res$n_samples      <- n_samples_cohort
  ptm_res$n_ranked_sites <- length(stats_sorted)
  ptm_res$n_ptmsigdb_hit <- n_in_ptm

  col_order <- c(
    "dataset", "stratum", "csn_subunit", "collection",
    "n_samples", "n_ranked_sites", "n_ptmsigdb_hit",
    "pathway", "scoring_mode", "n_up_sites", "n_down_sites",
    "pval", "padj", "log2err", "ES", "NES", "size", "leadingEdge"
  )
  col_order <- col_order[col_order %in% names(ptm_res)]
  ptm_res <- ptm_res[, col_order, drop = FALSE]
  ptm_res <- ptm_res[order(ptm_res$pval, -abs(ptm_res$NES)), ]
  rownames(ptm_res) <- NULL

  ptm_res
}

# ==============================================================================
# Section 6: Run PTM-SEA Across All Cohort x Stratum x Predictor Jobs
# ==============================================================================

message("\n============================================================")
message("  Running Preranked PTM-SEA (Unbiased Krug et al. 2019)")
message(sprintf("  Collections          : %s", paste(names(all_gene_sets), collapse = ", ")))
message(sprintf("  Signature size range : [%d, %d]", GSEA_MIN_SIZE, GSEA_MAX_SIZE))
message(sprintf("  fgsea nPermSimple    : %d | eps = %g | Seed = %d", GSEA_NPERM, GSEA_EPS, GSEA_SEED))
message(sprintf("  Bi-directional perms : %d (stage 1) -> %d (tail refinement)",
                GSEA_BIDIR_NPERM_INIT, GSEA_BIDIR_NPERM_MAX))
message("============================================================\n")

all_gsea_results <- list()
total_jobs  <- nrow(file_info) * length(all_gene_sets)
job_counter <- 0L

for (i in seq_len(nrow(file_info))) {
  fi       <- file_info[i, ]
  ds_id    <- fi$dataset
  stratum  <- fi$stratum
  subunit  <- fi$subunit
  dps_file <- fi$filepath

  for (coll_label in names(all_gene_sets)) {
    job_counter <- job_counter + 1L
    sig_list <- all_gene_sets[[coll_label]]

    message(sprintf("[%d/%d] %s | %s | %s | Collection: %s",
                    job_counter, total_jobs, ds_id, stratum, subunit, coll_label))

    res <- tryCatch(
      run_ptmsea_one(
        dps_filepath = dps_file,
        ds_id        = ds_id,
        stratum      = stratum,
        subunit      = subunit,
        sig_list     = sig_list,
        coll_label   = coll_label,
        label_map    = flank_to_label
      ),
      error = function(e) {
        message(sprintf("  ERROR: %s", conditionMessage(e)))
        NULL
      }
    )

    if (!is.null(res) && nrow(res) > 0L) {
      n_sig_005 <- sum(res$padj < 0.05, na.rm = TRUE)
      n_sig_025 <- sum(res$padj < 0.25, na.rm = TRUE)
      n_concord <- sum(res$padj < 0.05 & res$NES > 0, na.rm = TRUE)
      n_discord <- sum(res$padj < 0.05 & res$NES < 0, na.rm = TRUE)
      message(sprintf(
        "  Results: %d signatures | FDR < 0.05: %d (%d concordant, %d discordant) | FDR < 0.25: %d",
        nrow(res), n_sig_005, n_concord, n_discord, n_sig_025
      ))

      out_dir <- file.path(OUT_ROOT, stratum, ds_id)
      dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

      out_file <- file.path(
        out_dir,
        paste0(ds_id, "_", stratum, "_GSEA_", coll_label, "_predictor_", subunit, ".csv")
      )
      data.table::fwrite(res, out_file)

      key <- paste(ds_id, stratum, subunit, coll_label, sep = "|")
      all_gsea_results[[key]] <- res
    } else {
      message("  No results (skipped or empty)")
    }
  }
}

# ==============================================================================
# Section 7: Combined and Summary Outputs (Strictly from Current Run)
# ==============================================================================

if (length(all_gsea_results) > 0L) {
  grand_combined <- data.table::rbindlist(all_gsea_results, use.names = TRUE, fill = TRUE)

  strata_present <- unique(grand_combined$stratum)
  colls_present  <- unique(grand_combined$collection)

  for (st in strata_present) {
    st_data <- grand_combined[stratum == st]
    if (nrow(st_data) == 0L) next
    st_dir <- file.path(OUT_ROOT, st)
    dir.create(st_dir, showWarnings = FALSE, recursive = TRUE)

    for (cl in colls_present) {
      cl_data <- st_data[collection == cl]
      if (nrow(cl_data) == 0L) next
      cl_data <- cl_data[order(pval, -abs(NES))]
      data.table::fwrite(
        cl_data,
        file.path(st_dir, paste0("ALL_datasets_", st, "_GSEA_", cl, "_all_CSN_subunits.csv"))
      )
    }

    st_data <- st_data[order(pval, -abs(NES))]
    data.table::fwrite(
      st_data,
      file.path(st_dir, paste0("ALL_datasets_", st, "_GSEA_all_collections_all_CSN_subunits.csv"))
    )
  }

  grand_combined <- grand_combined[order(pval, -abs(NES))]
  grand_file <- file.path(OUT_ROOT, "ALL_datasets_ALL_strata_GSEA_all_collections_all_CSN_subunits.csv")
  data.table::fwrite(grand_combined, grand_file)
  message(sprintf("\nGrand combined CSV saved: %s", grand_file))

  safe_top_idx <- function(pv) {
    if (any(is.finite(pv))) which.min(pv) else NA_integer_
  }

  summary_df <- as.data.frame(grand_combined) %>%
    dplyr::group_by(dataset, stratum, csn_subunit, collection) %>%
    dplyr::summarise(
      n_samples             = dplyr::first(n_samples),
      n_ranked_sites        = dplyr::first(n_ranked_sites),
      n_ptmsigdb_hit        = dplyr::first(n_ptmsigdb_hit),
      n_signatures_tested   = dplyr::n(),
      n_sig_FDR_0.05        = sum(padj < 0.05, na.rm = TRUE),
      n_sig_FDR_0.10        = sum(padj < 0.10, na.rm = TRUE),
      n_sig_FDR_0.25        = sum(padj < 0.25, na.rm = TRUE),
      n_concordant_FDR_0.05 = sum(padj < 0.05 & NES > 0, na.rm = TRUE),
      n_discordant_FDR_0.05 = sum(padj < 0.05 & NES < 0, na.rm = TRUE),
      top_signature         = { idx <- safe_top_idx(pval); if (is.na(idx)) NA_character_ else pathway[idx] },
      top_signature_NES     = { idx <- safe_top_idx(pval); if (is.na(idx)) NA_real_ else NES[idx] },
      top_signature_padj    = { idx <- safe_top_idx(pval); if (is.na(idx)) NA_real_ else padj[idx] },
      .groups = "drop"
    )

  summary_file <- file.path(OUT_ROOT, "ALL_datasets_ALL_strata_GSEA_summary.csv")
  data.table::fwrite(summary_df, summary_file)
  message(sprintf("Summary CSV saved: %s", summary_file))

  for (st in strata_present) {
    st_summary <- summary_df[summary_df$stratum == st, , drop = FALSE]
    if (nrow(st_summary) == 0L) next
    data.table::fwrite(
      st_summary,
      file.path(OUT_ROOT, st, paste0("ALL_datasets_", st, "_GSEA_summary.csv"))
    )
  }

  message("\n========== PTM-SEA Summary ==========")
  print(as.data.frame(summary_df), row.names = FALSE)
} else {
  message("\nNo PTM-SEA results were generated.")
}

# ==============================================================================
# Section 8: Reproducibility Record
# ==============================================================================

session_file <- file.path(OUT_ROOT, "sessionInfo.txt")
writeLines(
  c(
    paste("Run date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste("Project root:", BASE_DIR),
    paste("DPS input root:", DPS_ROOT),
    paste("PTMsigDB file:", PTMSIGDB_FILE),
    paste("Output directory:", OUT_ROOT),
    sprintf(
      "Parameters: minSize=%d | maxSize=%d | nPermSimple=%d | bidirInit=%d | bidirMax=%d | eps=%g | seed=%d",
      GSEA_MIN_SIZE, GSEA_MAX_SIZE, GSEA_NPERM,
      GSEA_BIDIR_NPERM_INIT, GSEA_BIDIR_NPERM_MAX, GSEA_EPS, GSEA_SEED
    ),
    "",
    utils::capture.output(utils::sessionInfo())
  ),
  session_file
)
message(sprintf("Reproducibility log saved: %s", session_file))

message("\n============================================================")
message("  All PTM-SEA analyses completed!")
message(sprintf("  Output directory: %s", OUT_ROOT))
message("============================================================\n")
