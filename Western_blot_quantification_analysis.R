################################################################################
# SW-480 Western Blot Quantification: Normalization, Statistics, and Barplots
#
# Input : western blot quantification.xlsx
#         (3 independent biological replicates: "replicate 1", "replicate 2",
#          "replicate 3"; targets: COPS7A, COPS7B, E-cadherin, Snail, Vimentin;
#          loading control: β-actin; conditions: shCtrl, shCOPS7A #1/#2,
#          shCOPS7B #1/#2)
# Method:
#   1. Loading-control normalization within each lane and replicate:
#        Ratio = Target_Intensity / Beta_Actin_Intensity
#   2. Control fold-change normalization within each replicate and protein:
#        Fold_Change = Ratio / Ratio(shCtrl)   [shCtrl = 1.0 per replicate]
#   3. Descriptive statistics across n = 3 independent biological replicates:
#        Mean Fold Change, SD, SEM, and 95% confidence interval
#   4. Hypothesis testing vs. shCtrl (= 1.0):
#        Two-tailed one-sample t-test against mu = 1.0 (df = 2), mathematically
#        identical to a two-tailed paired t-test on per-replicate normalized
#        values vs. shCtrl. Also reports within-protein Benjamini-Hochberg
#        adjusted p-values and paired t-test p-values on Target/beta-actin
#        ratios in the exported CSV table for full statistical transparency.
# Output (in western_blot_quantification_results/):
#   - western_blot_quantification_statistics.csv
#   - western_blot_quantification_replicate_level.csv
#   - Individual 600 DPI LZW TIFF and vector PDF barplots for each protein
#     (with individual replicate points, mean +/- SD error bars, and p-value
#      significance brackets/asterisks)
#   - Combined 5-protein publication figures (2x3 grid and 1x5 row) in
#     600 DPI LZW TIFF and vector PDF formats
#   - sessionInfo.txt
################################################################################

# ==============================================================================
# Section 0: Package Verification and Loading
# ==============================================================================

required_cran <- c("readxl", "dplyr", "tidyr", "ggplot2", "cowplot")
missing_cran  <- required_cran[!vapply(required_cran, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_cran) > 0L) {
  stop(
    "Missing required CRAN package(s). Install via: install.packages(c(",
    paste(sprintf('"%s"', missing_cran), collapse = ", "), "))",
    call. = FALSE
  )
}

HAS_RAGG <- requireNamespace("ragg", quietly = TRUE)

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(cowplot)
})

# ==============================================================================
# Section 1: Portable Path Resolution and Global Configuration
# ==============================================================================

#' Resolve project root directory portably across macOS, Windows, and Linux
resolve_base_path <- function() {
  is_project_root <- function(dir_path) {
    file.exists(file.path(dir_path, "western blot quantification.xlsx")) ||
      file.exists(file.path(dir_path, "CSN_CPTAC_linkedomicskb.Rproj"))
  }

  # 1. Current working directory or its immediate parent
  if (is_project_root(getwd())) {
    return(normalizePath(getwd(), winslash = "/"))
  }
  if (is_project_root(dirname(getwd()))) {
    return(normalizePath(dirname(getwd()), winslash = "/"))
  }

  # 2. Script directory when invoked via `Rscript <script>.R`
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0L) {
    script_dir <- dirname(sub("^--file=", "", file_arg[1]))
    if (is_project_root(script_dir)) {
      return(normalizePath(script_dir, winslash = "/"))
    }
    if (is_project_root(dirname(script_dir))) {
      return(normalizePath(dirname(script_dir), winslash = "/"))
    }
  }

  # 3. Active source editor directory when sourced interactively in RStudio
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    ctx_path <- tryCatch(
      rstudioapi::getSourceEditorContext()$path,
      error = function(e) ""
    )
    if (nzchar(ctx_path)) {
      script_dir <- dirname(ctx_path)
      if (is_project_root(script_dir)) {
        return(normalizePath(script_dir, winslash = "/"))
      }
      if (is_project_root(dirname(script_dir))) {
        return(normalizePath(dirname(script_dir), winslash = "/"))
      }
    }
  }

  stop(
    "Could not locate 'western blot quantification.xlsx' relative to working ",
    "directory (", getwd(), "). Please setwd() to the project root first.",
    call. = FALSE
  )
}

BASE_DIR   <- resolve_base_path()
INPUT_XLSX <- file.path(BASE_DIR, "western blot quantification.xlsx")
OUTPUT_DIR <- file.path(BASE_DIR, "western_blot_quantification_results")
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

REPLICATE_SHEETS <- c("replicate 1", "replicate 2", "replicate 3")
TARGET_PROTEINS  <- c("COPS7A", "COPS7B", "E-cadherin", "Snail", "Vimentin")
LOADING_CONTROL  <- "β-actin"

RAW_TO_DISPLAY_COND <- c(
  "shCtrl"     = "shCtrl",
  "shCOPS7A#1" = "shCOPS7A #1",
  "shCOPS7A#2" = "shCOPS7A #2",
  "shCOPS7B#1" = "shCOPS7B #1",
  "shCOPS7B#2" = "shCOPS7B #2"
)
CONDITION_LEVELS <- unname(RAW_TO_DISPLAY_COND)

# MCP-matched colorblind-accessible palette (consistent with manuscript figures)
CONDITION_FILLS <- c(
  "shCtrl"      = "#8C96A0",
  "shCOPS7A #1" = "#5B9BD5",
  "shCOPS7A #2" = "#2B6CB0",
  "shCOPS7B #1" = "#E5738A",
  "shCOPS7B #2" = "#C03954"
)

CONDITION_BORDERS <- c(
  "shCtrl"      = "#3E464E",
  "shCOPS7A #1" = "#1F5A93",
  "shCOPS7A #2" = "#153A63",
  "shCOPS7B #1" = "#A62B45",
  "shCOPS7B #2" = "#7A182D"
)

# Deterministic horizontal offsets for the 3 biological replicates (prevents overplotting)
REPLICATE_OFFSETS <- c(
  "Replicate 1" = -0.125,
  "Replicate 2" =  0.000,
  "Replicate 3" =  0.125
)

OUT_DPI <- 600L

# ==============================================================================
# Section 2: Data Import, Two-Step Normalization, and Statistical Analysis
# ==============================================================================

read_western_blot_replicates <- function(xlsx_path) {
  if (!file.exists(xlsx_path)) {
    stop("Input Excel file not found: ", xlsx_path, call. = FALSE)
  }

  avail_sheets <- readxl::excel_sheets(xlsx_path)
  missing_sheets <- setdiff(REPLICATE_SHEETS, avail_sheets)
  if (length(missing_sheets) > 0L) {
    stop(
      "Missing expected sheet(s) in workbook: ",
      paste(missing_sheets, collapse = ", "),
      call. = FALSE
    )
  }

  rep_list <- lapply(seq_along(REPLICATE_SHEETS), function(i) {
    sh <- REPLICATE_SHEETS[i]
    df <- as.data.frame(
      suppressMessages(readxl::read_excel(xlsx_path, sheet = sh)),
      check.names = FALSE
    )
    colnames(df)[1] <- "Protein"
    df$Protein <- trimws(as.character(df$Protein))

    missing_cols <- setdiff(names(RAW_TO_DISPLAY_COND), colnames(df))
    if (length(missing_cols) > 0L) {
      stop(
        "Missing condition column(s) in sheet '", sh, "': ",
        paste(missing_cols, collapse = ", "),
        call. = FALSE
      )
    }

    missing_prots <- setdiff(c(TARGET_PROTEINS, LOADING_CONTROL), df$Protein)
    if (length(missing_prots) > 0L) {
      stop(
        "Missing protein row(s) in sheet '", sh, "': ",
        paste(missing_prots, collapse = ", "),
        call. = FALSE
      )
    }

    df_long <- df %>%
      dplyr::select(Protein, dplyr::all_of(names(RAW_TO_DISPLAY_COND))) %>%
      tidyr::pivot_longer(
        cols      = -Protein,
        names_to  = "Raw_Condition",
        values_to = "Raw_Intensity"
      ) %>%
      dplyr::mutate(
        Replicate     = paste0("Replicate ", i),
        Source_Sheet  = sh,
        Condition     = unname(RAW_TO_DISPLAY_COND[Raw_Condition]),
        Raw_Intensity = as.numeric(Raw_Intensity)
      )

    if (any(is.na(df_long$Raw_Intensity))) {
      stop("Non-numeric or missing intensity detected in sheet '", sh, "'.", call. = FALSE)
    }
    df_long
  })

  dplyr::bind_rows(rep_list)
}

compute_normalization_and_stats <- function(raw_long) {
  # Separate loading control (beta-actin)
  actin_df <- raw_long %>%
    dplyr::filter(Protein == LOADING_CONTROL) %>%
    dplyr::select(Replicate, Condition, Beta_Actin_Intensity = Raw_Intensity)

  # Step 1: Target / beta-actin; Step 2: Normalize to shCtrl (= 1.0) per replicate
  norm_df <- raw_long %>%
    dplyr::filter(Protein %in% TARGET_PROTEINS) %>%
    dplyr::left_join(actin_df, by = c("Replicate", "Condition")) %>%
    dplyr::mutate(
      Target_to_BetaActin_Ratio = Raw_Intensity / Beta_Actin_Intensity
    ) %>%
    dplyr::group_by(Replicate, Protein) %>%
    dplyr::mutate(
      shCtrl_Ratio           = Target_to_BetaActin_Ratio[Condition == "shCtrl"],
      Normalized_Fold_Change = Target_to_BetaActin_Ratio / shCtrl_Ratio
    ) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      Protein   = factor(Protein, levels = TARGET_PROTEINS),
      Condition = factor(Condition, levels = CONDITION_LEVELS),
      Replicate = factor(Replicate, levels = paste0("Replicate ", seq_along(REPLICATE_SHEETS)))
    ) %>%
    dplyr::arrange(Protein, Condition, Replicate)

  # Compute per-protein, per-condition summary and statistical tests vs. shCtrl
  stat_rows <- list()
  for (prot in TARGET_PROTEINS) {
    sub_prot <- norm_df %>% dplyr::filter(Protein == prot)
    ctrl_ratios <- sub_prot %>%
      dplyr::filter(Condition == "shCtrl") %>%
      dplyr::arrange(Replicate) %>%
      dplyr::pull(Target_to_BetaActin_Ratio)

    prot_stats <- lapply(CONDITION_LEVELS, function(cond) {
      sub_c <- sub_prot %>%
        dplyr::filter(Condition == cond) %>%
        dplyr::arrange(Replicate)

      fc_vals    <- sub_c$Normalized_Fold_Change
      ratio_vals <- sub_c$Target_to_BetaActin_Ratio
      n_rep      <- length(fc_vals)
      mean_fc    <- mean(fc_vals)
      sd_fc      <- stats::sd(fc_vals)
      sem_fc     <- sd_fc / sqrt(n_rep)

      if (cond == "shCtrl") {
        ci_low      <- 1.0
        ci_high     <- 1.0
        t_stat      <- NA_real_
        df_val      <- NA_integer_
        p_val       <- NA_real_
        sig_lbl     <- "Ref"
        p_pair_rat  <- NA_real_
      } else {
        tt_one <- stats::t.test(fc_vals, mu = 1.0, alternative = "two.sided")
        tt_rat <- stats::t.test(ratio_vals, ctrl_ratios, paired = TRUE, alternative = "two.sided")
        ci_low     <- unname(tt_one$conf.int[1])
        ci_high    <- unname(tt_one$conf.int[2])
        t_stat     <- unname(tt_one$statistic)
        df_val     <- as.integer(unname(tt_one$parameter))
        p_val      <- unname(tt_one$p.value)
        p_pair_rat <- unname(tt_rat$p.value)
        sig_lbl    <- if (p_val < 0.001) {
          "***"
        } else if (p_val < 0.01) {
          "**"
        } else if (p_val < 0.05) {
          "*"
        } else {
          "ns"
        }
      }

      data.frame(
        Protein                           = prot,
        Condition                         = cond,
        n                                 = n_rep,
        Replicate_1_FC                    = fc_vals[1],
        Replicate_2_FC                    = fc_vals[2],
        Replicate_3_FC                    = fc_vals[3],
        Mean_Fold_Change                  = mean_fc,
        SD                                = sd_fc,
        SEM                               = sem_fc,
        CI95_Lower                        = ci_low,
        CI95_Upper                        = ci_high,
        t_statistic                       = t_stat,
        df                                = df_val,
        p_value                           = p_val,
        Significance                      = sig_lbl,
        Paired_t_pvalue_on_BetaActin_Ratio = p_pair_rat,
        Mean_Target_to_BetaActin_Ratio    = mean(ratio_vals),
        SD_Target_to_BetaActin_Ratio      = stats::sd(ratio_vals),
        stringsAsFactors                  = FALSE
      )
    })

    prot_df <- dplyr::bind_rows(prot_stats)
    # Benjamini-Hochberg adjusted p-value across the 4 knockdown comparisons per protein
    prot_df$p_adj_BH_within_protein <- NA_real_
    kd_idx <- which(prot_df$Condition != "shCtrl")
    prot_df$p_adj_BH_within_protein[kd_idx] <- stats::p.adjust(
      prot_df$p_value[kd_idx],
      method = "BH"
    )
    stat_rows[[prot]] <- prot_df
  }

  stats_df <- dplyr::bind_rows(stat_rows) %>%
    dplyr::select(
      Protein, Condition, n,
      Replicate_1_FC, Replicate_2_FC, Replicate_3_FC,
      Mean_Fold_Change, SD, SEM, CI95_Lower, CI95_Upper,
      t_statistic, df, p_value, p_adj_BH_within_protein, Significance,
      Paired_t_pvalue_on_BetaActin_Ratio,
      Mean_Target_to_BetaActin_Ratio, SD_Target_to_BetaActin_Ratio
    ) %>%
    dplyr::mutate(
      Protein   = factor(Protein, levels = TARGET_PROTEINS),
      Condition = factor(Condition, levels = CONDITION_LEVELS)
    )

  list(norm_df = norm_df, stats_df = stats_df)
}

# ==============================================================================
# Section 3: Publication-Grade Graphics Device Helpers
# ==============================================================================

#' Open a portable 600 DPI LZW TIFF graphics device across macOS, Linux, and Windows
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

#' Export a ggplot/cowplot object as vector PDF and 600 DPI LZW TIFF
save_pdf_and_tiff <- function(plot_obj, out_base, width, height, dpi = OUT_DPI) {
  pdf_file  <- paste0(out_base, ".pdf")
  tiff_file <- paste0(out_base, ".tiff")

  ggplot2::ggsave(
    filename  = pdf_file,
    plot      = plot_obj,
    device    = grDevices::pdf,
    width     = width,
    height    = height,
    units     = "in",
    bg        = "white",
    limitsize = FALSE
  )

  open_tiff_device(filename = tiff_file, width = width, height = height, dpi = dpi)
  tryCatch(print(plot_obj), finally = grDevices::dev.off())

  message(sprintf("  Saved figure: %s (.pdf, .tiff)", basename(out_base)))
  invisible(list(pdf = pdf_file, tiff = tiff_file))
}

# ==============================================================================
# Section 4: Publication-Grade Barplot Constructor (Per Protein)
# ==============================================================================

build_protein_barplot <- function(
    protein_name,
    norm_df,
    stats_df,
    show_y_title   = TRUE,
    show_subtitle  = FALSE,
    compact_mode   = FALSE
) {
  sub_pts <- norm_df %>%
    dplyr::filter(Protein == protein_name) %>%
    dplyr::mutate(
      x_num = as.numeric(Condition) + unname(REPLICATE_OFFSETS[as.character(Replicate)])
    )

  sub_sum <- stats_df %>%
    dplyr::filter(Protein == protein_name) %>%
    dplyr::mutate(
      x_num    = as.numeric(Condition),
      err_low  = pmax(0, Mean_Fold_Change - SD),
      err_high = Mean_Fold_Change + SD
    )

  # Determine per-bar visual ceiling (max of Mean+SD and individual replicate points)
  bar_top <- vapply(seq_along(CONDITION_LEVELS), function(i) {
    cond_i <- CONDITION_LEVELS[i]
    m_sd   <- sub_sum$err_high[sub_sum$Condition == cond_i]
    pts_i  <- sub_pts$Normalized_Fold_Change[sub_pts$Condition == cond_i]
    max(c(m_sd, pts_i), na.rm = TRUE)
  }, numeric(1))

  data_max <- max(bar_top, 1.0)

  # Build stepped significance brackets from shCtrl (x = 1) to significant bars
  sig_df <- sub_sum %>%
    dplyr::filter(Condition != "shCtrl", Significance %in% c("*", "**", "***")) %>%
    dplyr::arrange(x_num)

  bracket_list <- list()
  if (nrow(sig_df) > 0L) {
    # Dynamic step size proportional to data range
    base_gap  <- max(0.11, data_max * 0.065)
    step_inc  <- max(0.17, data_max * 0.105)
    tick_drop <- max(0.035, data_max * 0.022)
    star_pad  <- max(0.025, data_max * 0.014)

    prev_bracket_y <- -Inf
    for (k in seq_len(nrow(sig_df))) {
      x_end    <- sig_df$x_num[k]
      span_max <- max(bar_top[1:x_end])
      y_line   <- max(span_max + base_gap, prev_bracket_y + step_inc)
      prev_bracket_y <- y_line

      bracket_list[[k]] <- data.frame(
        x_start   = 1.0,
        x_end     = x_end,
        x_mid     = (1.0 + x_end) / 2.0,
        y_line    = y_line,
        y_tick    = y_line - tick_drop,
        y_star    = y_line + star_pad,
        label     = sig_df$Significance[k],
        stringsAsFactors = FALSE
      )
    }
  }
  brackets_df <- if (length(bracket_list) > 0L) dplyr::bind_rows(bracket_list) else NULL

  # Compute clean y-axis upper limit and tick breaks
  top_needed <- max(
    data_max * 1.16,
    if (!is.null(brackets_df)) max(brackets_df$y_star) + max(0.14, data_max * 0.08) else 0
  )

  if (top_needed <= 1.6) {
    y_step <- 0.5
    y_max  <- 1.6
    y_brks <- c(0, 0.5, 1.0, 1.5)
  } else if (top_needed <= 2.2) {
    y_step <- 0.5
    y_max  <- ceiling(top_needed / 0.25) * 0.25
    y_brks <- seq(0, floor(y_max / 0.5) * 0.5, by = 0.5)
  } else if (top_needed <= 2.75) {
    y_step <- 0.5
    y_max  <- ceiling(top_needed / 0.5) * 0.5
    y_brks <- seq(0, y_max, by = 0.5)
  } else {
    y_step <- 1.0
    y_max  <- ceiling(top_needed / 0.5) * 0.5
    y_brks <- seq(0, floor(y_max / 1.0) * 1.0, by = 1.0)
  }

  # Typography scaling for single-panel vs. compact multi-panel layouts
  title_sz <- if (compact_mode) 10.5 else 11.5
  axis_ttl <- if (compact_mode)  8.8 else  9.8
  axis_txt <- if (compact_mode)  8.0 else  8.8
  pt_size  <- if (compact_mode)  1.8 else  2.15
  star_sz  <- if (compact_mode)  3.9 else  4.3

  y_title_str <- if (show_y_title) {
    "Relative protein level\n(fold change vs. shCtrl)"
  } else {
    NULL
  }

  p <- ggplot2::ggplot() +
    # Baseline reference line at shCtrl = 1.0
    ggplot2::geom_hline(
      yintercept = 1.0,
      linetype   = "dashed",
      color      = "#64748B",
      linewidth  = 0.38
    ) +
    # Mean bars
    ggplot2::geom_col(
      data      = sub_sum,
      mapping   = ggplot2::aes(x = x_num, y = Mean_Fold_Change, fill = Condition, color = Condition),
      width     = 0.62,
      alpha     = 0.78,
      linewidth = 0.45
    ) +
    # Mean +/- SD error bars (knockdown conditions; shCtrl has SD = 0 by normalization)
    ggplot2::geom_errorbar(
      data      = dplyr::filter(sub_sum, Condition != "shCtrl"),
      mapping   = ggplot2::aes(x = x_num, ymin = err_low, ymax = err_high),
      width     = 0.22,
      linewidth = 0.48,
      color     = "#111827"
    ) +
    # Individual biological replicate data points (n = 3)
    ggplot2::geom_point(
      data    = sub_pts,
      mapping = ggplot2::aes(x = x_num, y = Normalized_Fold_Change),
      shape   = 21,
      size    = pt_size,
      stroke  = 0.58,
      fill    = "white",
      color   = "#111827"
    ) +
    ggplot2::scale_fill_manual(values = CONDITION_FILLS, drop = FALSE) +
    ggplot2::scale_color_manual(values = CONDITION_BORDERS, drop = FALSE) +
    ggplot2::scale_x_continuous(
      breaks = seq_along(CONDITION_LEVELS),
      labels = CONDITION_LEVELS,
      expand = ggplot2::expansion(add = 0.55)
    ) +
    ggplot2::scale_y_continuous(
      breaks = y_brks,
      labels = function(x) sprintf("%.1f", x),
      limits = c(0, y_max),
      expand = ggplot2::expansion(mult = c(0, 0.02))
    ) +
    ggplot2::labs(
      title    = protein_name,
      subtitle = if (show_subtitle) expression("SW-480 (mean " %+-% " SD, " * italic(n) * " = 3)") else NULL,
      x        = NULL,
      y        = y_title_str
    ) +
    ggplot2::theme_classic(base_size = 10, base_family = "Helvetica") +
    ggplot2::theme(
      legend.position  = "none",
      plot.title       = ggplot2::element_text(
        size   = title_sz,
        face   = "bold",
        color  = "#111827",
        hjust  = 0.5,
        margin = ggplot2::margin(b = if (show_subtitle) 2 else 6)
      ),
      plot.subtitle    = ggplot2::element_text(
        size   = 8.2,
        color  = "#4B5563",
        hjust  = 0.5,
        margin = ggplot2::margin(b = 6)
      ),
      axis.title.y     = ggplot2::element_text(
        size   = axis_ttl,
        face   = "bold",
        color  = "#1F2937",
        margin = ggplot2::margin(r = 5)
      ),
      axis.text.x      = ggplot2::element_text(
        size   = axis_txt,
        color  = "#111827",
        angle  = 38,
        hjust  = 1,
        vjust  = 1
      ),
      axis.text.y      = ggplot2::element_text(
        size   = axis_txt,
        color  = "#111827"
      ),
      axis.line        = ggplot2::element_line(color = "#111827", linewidth = 0.48),
      axis.ticks       = ggplot2::element_line(color = "#111827", linewidth = 0.45),
      axis.ticks.length = grid::unit(3, "pt"),
      plot.margin      = ggplot2::margin(t = 6, r = 7, b = 4, l = 6),
      plot.background  = ggplot2::element_rect(fill = "white", color = NA),
      panel.background = ggplot2::element_rect(fill = "white", color = NA)
    )

  # Add significance brackets and asterisks vs. shCtrl
  if (!is.null(brackets_df) && nrow(brackets_df) > 0L) {
    p <- p +
      # Horizontal bracket segment
      ggplot2::geom_segment(
        data        = brackets_df,
        mapping     = ggplot2::aes(x = x_start, xend = x_end, y = y_line, yend = y_line),
        linewidth   = 0.42,
        color       = "#111827",
        inherit.aes = FALSE
      ) +
      # Left downward tick (shCtrl)
      ggplot2::geom_segment(
        data        = brackets_df,
        mapping     = ggplot2::aes(x = x_start, xend = x_start, y = y_line, yend = y_tick),
        linewidth   = 0.42,
        color       = "#111827",
        inherit.aes = FALSE
      ) +
      # Right downward tick (knockdown condition)
      ggplot2::geom_segment(
        data        = brackets_df,
        mapping     = ggplot2::aes(x = x_end, xend = x_end, y = y_line, yend = y_tick),
        linewidth   = 0.42,
        color       = "#111827",
        inherit.aes = FALSE
      ) +
      # Significance asterisks
      ggplot2::geom_text(
        data        = brackets_df,
        mapping     = ggplot2::aes(x = x_mid, y = y_star, label = label),
        size        = star_sz,
        fontface    = "bold",
        color       = "#111827",
        vjust       = 0.2,
        family      = "Helvetica",
        inherit.aes = FALSE
      )
  }

  p
}

#' Build a clean legend and statistical annotation card for the 6th grid slot
build_legend_note_panel <- function() {
  swatch_y <- c(0.75, 0.67, 0.59, 0.51, 0.43)
  swatch_h <- 0.026

  ggplot2::ggplot() +
    # Subtle enclosing card border for visual balance
    ggplot2::annotate(
      "rect", xmin = 0.03, xmax = 0.97, ymin = 0.04, ymax = 0.96,
      fill = "#F8FAFC", color = "#CBD5E1", linewidth = 0.45
    ) +
    # Card title
    ggplot2::annotate(
      "text", x = 0.09, y = 0.91, label = "SW-480 Western Blot\nQuantification",
      hjust = 0, vjust = 1, size = 3.25, fontface = "bold", color = "#111827",
      family = "Helvetica", lineheight = 1.15
    ) +
    # Condition color swatches
    ggplot2::geom_rect(
      data = data.frame(
        ymin = swatch_y - swatch_h,
        ymax = swatch_y + swatch_h
      ),
      mapping   = ggplot2::aes(xmin = 0.09, xmax = 0.21, ymin = ymin, ymax = ymax),
      fill      = unname(CONDITION_FILLS),
      color     = unname(CONDITION_BORDERS),
      alpha     = 0.80,
      linewidth = 0.40
    ) +
    ggplot2::annotate(
      "text",
      x = 0.26, y = swatch_y,
      label = CONDITION_LEVELS,
      hjust = 0, vjust = 0.5, size = 2.75, color = "#1F2937", family = "Helvetica"
    ) +
    # Individual replicate dot legend
    ggplot2::annotate(
      "point", x = 0.15, y = 0.35, shape = 21, size = 1.95, stroke = 0.58,
      fill = "white", color = "#111827"
    ) +
    ggplot2::annotate(
      "text", x = 0.26, y = 0.35,
      label = expression("Biological replicate (" * italic(n) * " = 3)"),
      hjust = 0, vjust = 0.5, size = 2.60, color = "#374151", family = "Helvetica"
    ) +
    # Divider line
    ggplot2::annotate(
      "segment", x = 0.09, xend = 0.91, y = 0.295, yend = 0.295,
      color = "#CBD5E1", linewidth = 0.35
    ) +
    # Plotmath multi-line statistical notes (renders crisp beta, +/-, >= in vector PDF & TIFF)
    ggplot2::annotate(
      "text", x = 0.09, y = 0.255,
      label = expression("Bars: mean " %+-% " SD (norm. to " * beta * "-actin & shCtrl)"),
      hjust = 0, vjust = 0.5, size = 2.18, color = "#4B5563", family = "Helvetica"
    ) +
    ggplot2::annotate(
      "text", x = 0.09, y = 0.200,
      label = expression("Test: 2-tailed one-sample " * italic(t) * "-test vs. 1.0"),
      hjust = 0, vjust = 0.5, size = 2.18, color = "#4B5563", family = "Helvetica"
    ) +
    ggplot2::annotate(
      "text", x = 0.09, y = 0.145,
      label = expression("*" ~ italic(p) < 0.05 * ",  **" ~ italic(p) < 0.01 * ",  ***" ~ italic(p) < 0.001),
      hjust = 0, vjust = 0.5, size = 2.18, color = "#4B5563", family = "Helvetica"
    ) +
    ggplot2::annotate(
      "text", x = 0.09, y = 0.090,
      label = expression("Unmarked: not significant (" * italic(p) >= 0.05 * ")"),
      hjust = 0, vjust = 0.5, size = 2.18, color = "#4B5563", family = "Helvetica"
    ) +
    ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") +
    ggplot2::theme_void() +
    ggplot2::theme(
      plot.background  = ggplot2::element_rect(fill = "white", color = NA),
      panel.background = ggplot2::element_rect(fill = "white", color = NA),
      plot.margin      = ggplot2::margin(t = 8, r = 6, b = 8, l = 6)
    )
}

# ==============================================================================
# Section 5: Run Full Pipeline (Read -> Normalize -> Stats -> Export CSV & Plots)
# ==============================================================================

message("Reading raw Western blot quantification from: ", INPUT_XLSX)
raw_long <- read_western_blot_replicates(INPUT_XLSX)

message("Performing two-step normalization (Target/beta-actin -> Fold Change vs. shCtrl) and statistical analysis...")
res      <- compute_normalization_and_stats(raw_long)
norm_df  <- res$norm_df
stats_df <- res$stats_df

# Export CSV tables
stats_csv <- file.path(OUTPUT_DIR, "western_blot_quantification_statistics.csv")
rep_csv   <- file.path(OUTPUT_DIR, "western_blot_quantification_replicate_level.csv")

utils::write.csv(stats_df, stats_csv, row.names = FALSE)
utils::write.csv(norm_df,  rep_csv,   row.names = FALSE)
message("Saved statistics CSV     : ", stats_csv)
message("Saved replicate-level CSV: ", rep_csv)

# Print clean console summary
message("\n=== Statistical Summary (Two-tailed one-sample t-test vs. shCtrl = 1.0, n = 3) ===")
summary_print <- stats_df %>%
  dplyr::mutate(
    Mean_FC = round(Mean_Fold_Change, 4),
    SD      = round(SD, 4),
    SEM     = round(SEM, 4),
    t_stat  = round(t_statistic, 3),
    p_value = signif(p_value, 4)
  ) %>%
  dplyr::select(Protein, Condition, Mean_FC, SD, SEM, t_stat, p_value, Significance)
print(as.data.frame(summary_print), row.names = FALSE)

# 1. Export individual publication-grade barplots (1 per protein, MCP 1-column width)
message("\nExporting individual gene barplots (600 DPI LZW TIFF + vector PDF)...")
for (prot in TARGET_PROTEINS) {
  p_single <- build_protein_barplot(
    protein_name  = prot,
    norm_df       = norm_df,
    stats_df      = stats_df,
    show_y_title  = TRUE,
    show_subtitle = TRUE,
    compact_mode  = FALSE
  )
  safe_name <- gsub("[^A-Za-z0-9_-]", "_", prot)
  save_pdf_and_tiff(
    plot_obj = p_single,
    out_base = file.path(OUTPUT_DIR, paste0("Western_blot_barplot_", safe_name)),
    width    = 3.4,
    height   = 3.5,
    dpi      = OUT_DPI
  )
}

# 2. Export combined 2x3 multi-panel publication figure (MCP 2-column width: 7.4 x 5.4 in)
message("\nExporting combined 5-protein publication figures (grid and horizontal strip)...")
raw_grid_panels <- lapply(seq_along(TARGET_PROTEINS), function(i) {
  prot <- TARGET_PROTEINS[i]
  build_protein_barplot(
    protein_name  = prot,
    norm_df       = norm_df,
    stats_df      = stats_df,
    show_y_title  = (i %in% c(1L, 4L)),
    show_subtitle = FALSE,
    compact_mode  = TRUE
  )
})

# Align the 5 data panels tightly on all axes while letting the legend card use full quadrant height
aligned_5 <- cowplot::align_plots(plotlist = raw_grid_panels, align = "hv", axis = "tblr")
legend_card <- build_legend_note_panel()

combined_grid <- cowplot::plot_grid(
  plotlist = c(aligned_5, list(legend_card)),
  ncol     = 3,
  nrow     = 2
)

save_pdf_and_tiff(
  plot_obj = combined_grid,
  out_base = file.path(OUTPUT_DIR, "Western_blot_barplot_all_proteins_grid"),
  width    = 7.4,
  height   = 5.4,
  dpi      = OUT_DPI
)

# 3. Export combined 1x5 horizontal strip (ideal beside/below Figure 4G)
row_panels <- lapply(seq_along(TARGET_PROTEINS), function(i) {
  prot <- TARGET_PROTEINS[i]
  build_protein_barplot(
    protein_name  = prot,
    norm_df       = norm_df,
    stats_df      = stats_df,
    show_y_title  = (i == 1L),
    show_subtitle = FALSE,
    compact_mode  = TRUE
  )
})

row_body <- cowplot::plot_grid(
  plotlist   = row_panels,
  ncol       = 5,
  nrow       = 1,
  rel_widths = c(1.16, 1.0, 1.0, 1.0, 1.0),
  align      = "h",
  axis       = "tb"
)

row_footer <- cowplot::ggdraw() +
  cowplot::draw_label(
    expression(
      "SW-480 Western blot quantification (mean " %+-% " SD, " * italic(n) *
      " = 3 independent biological replicates; normalized to " * beta *
      "-actin and shCtrl = 1.0). Two-tailed one-sample " * italic(t) *
      "-test vs. shCtrl: *" ~ italic(p) < 0.05 * ", **" ~ italic(p) < 0.01 *
      ", ***" ~ italic(p) < 0.001 * "."
    ),
    x = 0.5, y = 0.5, hjust = 0.5, vjust = 0.5,
    size = 7.8, color = "#374151", fontfamily = "Helvetica"
  )

combined_row <- cowplot::plot_grid(
  row_body,
  row_footer,
  ncol        = 1,
  rel_heights = c(1.0, 0.09)
)

save_pdf_and_tiff(
  plot_obj = combined_row,
  out_base = file.path(OUTPUT_DIR, "Western_blot_barplot_all_proteins_row"),
  width    = 10.5,
  height   = 3.1,
  dpi      = OUT_DPI
)

# Write sessionInfo for reproducibility
writeLines(
  capture.output(sessionInfo()),
  file.path(OUTPUT_DIR, "sessionInfo.txt")
)

message("\nAll Western blot quantification outputs completed in: ", OUTPUT_DIR)
