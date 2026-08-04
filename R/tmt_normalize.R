# TMT intensity filtering and normalization.
#
# Extracted verbatim from OGlycoTM/data_analysis/data_normalization.R, where these two
# functions had been copy-pasted into four scripts (data_normalization.R, OGalNAc_analysis.R,
# OGalNAc_site_violin_logFC.R, OGalNAc_site_norm_and_plot.R). The bodies are unchanged so that
# output stays byte-identical to the published pipeline.
#
# Requires: dplyr/tibble (tidyverse), edgeR.

#' Drop rows with a zero or NA in any intensity channel
#'
#' @param data           a data frame / tibble
#' @param intensity_cols character vector of intensity column names
#' @return data with incomplete rows removed
filter_zero_na <- function(data, intensity_cols) {
  data |>
    dplyr::filter(dplyr::if_all(dplyr::all_of(intensity_cols), ~ . > 0 & !is.na(.)))
}

#' Sample-loading (SL) normalization followed by TMM
#'
#' Keeps every original column and appends `<col>_sl` and `<col>_sl_tmm`.
#'
#' SL assumes each channel's total signal should be equal across samples; TMM (edgeR's
#' `calcNormFactors`) then equalises the medians. Note the TMM factors are *divided* out,
#' matching the original implementation.
#'
#' @param data           a data frame / tibble
#' @param intensity_cols character vector of intensity column names
#' @return data with `_sl` and `_sl_tmm` columns appended
normalize_intensity <- function(data, intensity_cols) {
  if (missing(intensity_cols)) {
    stop("normalize_intensity(): supply intensity_cols explicitly. ",
         "The OGlycoTM original defaulted to its own six TMT channels; ",
         "a shared helper must not assume an experimental design.")
  }

  intensity_matrix <- data |>
    dplyr::select(dplyr::all_of(intensity_cols)) |>
    as.matrix()

  # Step 1: sample loading (SL)
  col_sums    <- colSums(intensity_matrix)
  target_mean <- mean(col_sums)
  sl_factors  <- target_mean / col_sums
  intensity_sl <- sweep(intensity_matrix, 2, sl_factors, FUN = "*")

  intensity_sl_tb <- tibble::as_tibble(intensity_sl)
  colnames(intensity_sl_tb) <- paste0(intensity_cols, "_sl")

  # Step 2: TMM on the SL-normalized matrix
  tmm_factors      <- edgeR::calcNormFactors(intensity_sl)
  intensity_sl_tmm <- sweep(intensity_sl, 2, tmm_factors, FUN = "/")

  intensity_sl_tmm_tb <- tibble::as_tibble(intensity_sl_tmm)
  colnames(intensity_sl_tmm_tb) <- paste0(intensity_cols, "_sl_tmm")

  dplyr::bind_cols(data, intensity_sl_tb, intensity_sl_tmm_tb)
}
