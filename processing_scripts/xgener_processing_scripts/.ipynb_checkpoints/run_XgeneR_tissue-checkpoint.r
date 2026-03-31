#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(optparse)
  library(dplyr)
  library(purrr)
  library(tidyr)
  library(tibble)
  library(edgeR)
  library(XgeneR)
  library(ggplot2)
})

# ----------------------------- CLI ------------------------------------------

option_list <- list(
  make_option(c("-d", "--data_base_path"), type = "character", help = "Base path containing per-strain CSVs."),
  make_option(c("-o", "--out_path"),       type = "character", help = "Output directory for figures and CSVs."),
  make_option(c("-t", "--tissue"),         type = "character", help = "Tissue name (used for subdir naming)."),

  make_option(c("-s", "--strains"), type = "character",
              default = "A_J,NOD_ShiLtJ,NZO_HlLtJ,WSB_EiJ,129S1_SvImJ,CAST_EiJ,PWK_PhJ",
              help = "Comma-separated list of strains to process [default: %default]"),

  make_option(c("--alpha"),       type = "double",    default = 0.01,  help = "Alpha for getAssignmentsAndPlot() [default: %default]"),
  make_option(c("--dpi"),         type = "integer",   default = 300,   help = "DPI for saved figures [default: %default]"),
  make_option(c("--subtype_col"), type = "character", default = "subtype",
              help = "Column name for cell type annotation [default: %default]")
)

opt <- parse_args(OptionParser(option_list = option_list), positional_arguments = FALSE)

required <- c("data_base_path", "out_path", "tissue")
missing  <- required[!nzchar(trimws(unlist(opt[required])))]
if (length(missing)) {
  stop("Missing required option(s): ", paste(missing, collapse = ", "))
}

data_base_path <- normalizePath(opt$data_base_path, mustWork = TRUE)
out_path       <- opt$out_path
tissue         <- opt$tissue
all_strains    <- strsplit(opt$strains, ",", fixed = TRUE)[[1]] |> trimws()
alpha          <- opt$alpha
dpi            <- opt$dpi
subtype_col    <- opt$subtype_col

dir.create(file.path(out_path, tissue), recursive = TRUE, showWarnings = FALSE)

message("==> Configuration")
message("data_base_path : ", data_base_path)
message("out_path       : ", out_path)
message("tissue         : ", tissue)
message("strains        : ", paste(all_strains, collapse = ", "))
message("alpha          : ", alpha)
message("dpi            : ", dpi)
message("subtype_col    : ", subtype_col)

# ----------------------------- Load function ---------------------------------

load_data <- function(counts_path, metadata_path) {
  counts_df <- read.csv(counts_path, row.names = 1, stringsAsFactors = FALSE, check.names = FALSE)
  counts    <- t(as.matrix(counts_df))   # genes x samples

  metadata <- read.csv(metadata_path, row.names = 1, stringsAsFactors = FALSE, check.names = FALSE)

  shared   <- intersect(colnames(counts), rownames(metadata))
  counts   <- counts[, shared, drop = FALSE]
  metadata <- metadata[shared, , drop = FALSE]

  list(counts = counts, metadata = metadata)
}

# ----------------------------- Main ------------------------------------------

results_all <- list()

x_genes_path <- "/dfs9/seyedam-lab/weberrl/crsp_transfer/ryantransfer/F1_IGVF/allele_specific_processing/x_chromosome_genes.csv"
x_genes <- read.csv(x_genes_path, stringsAsFactors = FALSE) |>
  dplyr::pull(gene_name_unmodified) |>
  unique()

message("Loaded ", length(x_genes), " X-chromosome genes to exclude.")

for (strain in all_strains) {
  message("\n======== Processing strain: ", strain, " ========")

  df_path   <- file.path(data_base_path, tissue, paste0(strain, "_xgener_input_dataframe_FILTERED.csv"))
  meta_path <- file.path(data_base_path, tissue, paste0(strain, "_xgener_input_metadata_FILTERED.csv"))

  if (!file.exists(df_path) || !file.exists(meta_path)) {
    warning("Missing files for strain ", strain, " — skipping.")
    next
  }

  dat <- tryCatch(load_data(df_path, meta_path), error = function(e) {
    warning("Failed to load data for strain ", strain, ": ", conditionMessage(e))
    NULL
  })
  if (is.null(dat)) next

  metadata <- dat$metadata
  counts   <- dat$counts

  subtypes <- sort(unique(metadata[[subtype_col]]))
  if (!length(subtypes)) {
    warning("No subtypes found for strain ", strain, " — skipping.")
    next
  }

  figure_out_dir <- file.path(out_path, tissue)
  dir.create(figure_out_dir, recursive = TRUE, showWarnings = FALSE)

  for (st in subtypes) {
    message("  → Subtype: ", st)

    samps     <- rownames(metadata)[metadata[[subtype_col]] == st]
    meta_st   <- metadata[samps, , drop = FALSE]
    counts_st <- counts[, samps, drop = FALSE]

    # Drop genes where all samples are NA
    all_na <- apply(counts_st, 1, function(x) all(is.na(x)))
    if (any(all_na)) {
      message("    → Dropping ", sum(all_na), " all-NA genes")
      counts_st <- counts_st[!all_na, , drop = FALSE]
    }

    # Drop genes with any NA (edgeR requirement)
    any_na <- apply(counts_st, 1, function(x) any(is.na(x)))
    if (any(any_na)) {
      message("    → Dropping ", sum(any_na), " partial-NA genes")
      counts_st <- counts_st[!any_na, , drop = FALSE]
    }

    # Drop X-chromosome genes
    x_to_remove <- intersect(rownames(counts_st), x_genes)
    if (length(x_to_remove) > 0) {
      message("    → Removing ", length(x_to_remove), " X-chromosome genes")
      counts_st <- counts_st[!rownames(counts_st) %in% x_to_remove, , drop = FALSE]
    }

    # Drop samples with 0 cells or 0 counts
    zero_samples <- meta_st$psbulk_cells == 0 | meta_st$psbulk_counts == 0
    if (any(zero_samples)) {
      message("    → Removing ", sum(zero_samples), " samples with 0 cells or 0 counts")
      meta_st   <- meta_st[!zero_samples, , drop = FALSE]
      counts_st <- counts_st[, rownames(meta_st), drop = FALSE]
    }

    if (ncol(counts_st) < 4) {
      message("    → Skipping ", st, ": fewer than 4 valid samples after cleanup.")
      next
    }

    fit <- tryCatch(
      new("fitObject",
          counts         = counts_st,
          metadata       = meta_st,
          covariate_cols = c("dataset", "Sex"),
          fields_to_test = NULL) %>% fit_edgeR(),
      error = function(e) {
        warning("fit_edgeR() failed for ", strain, " / ", st, ": ", conditionMessage(e))
        NULL
      }
    )
    if (is.null(fit)) next

    results <- tryCatch(
      getAssignmentsAndPlot(fit, alpha = alpha),
      error = function(e) {
        warning("getAssignmentsAndPlot() failed for ", strain, " / ", st, ": ", conditionMessage(e))
        NULL
      }
    )
    if (is.null(results)) next

    figure_prefix <- gsub("/", "-", paste0(strain, "_", st, "_"))

    tri_plot_name <- file.path(figure_out_dir, paste0(figure_prefix, "tri_plot.png"))
    try(ggsave(tri_plot_name, plot = results$plot, width = 4, height = 10, units = "in", dpi = dpi))

    reg_histogram_name <- file.path(figure_out_dir, paste0(figure_prefix, "regulatory_histogram.png"))
    try({
      reg_histogram <- plotRegulatoryHistogram(results$df, title = "Regulatory assignments")
      ggsave(reg_histogram_name, plot = reg_histogram, width = 4.5, height = 3.5, units = "in", dpi = dpi)
    })

    result_dataframe           <- results$df
    result_dataframe$strain    <- strain
    result_dataframe[[subtype_col]] <- st

    df_file_name <- file.path(figure_out_dir, paste0(figure_prefix, "results_DF.csv"))
    write.csv(result_dataframe, df_file_name, row.names = FALSE)

    results_all[[paste(strain, st, sep = "||")]] <- result_dataframe
  }
}

# ----------------------------- Aggregate & save ------------------------------

if (length(results_all)) {
  full_results <- dplyr::bind_rows(results_all)
  full_out_csv <- file.path(out_path, paste0(tissue, "_full_reg_output_DF.csv"))
  write.csv(full_results, full_out_csv, row.names = FALSE)
  message("\nWrote aggregated results to: ", full_out_csv)
} else {
  warning("\nNo results to aggregate — nothing written.")
}
