# limma differential-expression helpers for TMT designs.
#
# Extracted verbatim from OGlycoTM/data_analysis/differential_analysis.R, where run_limma_DE()
# had been re-implemented in OGalNAc_analysis.R and compare_filtering_approaches.R, and where
# NGlycoMM/data_analysis/limma_glycoprotein_diff.R re-derives the same pattern.
#
# Requires: dplyr/tibble (tidyverse), limma.

#' Moderated t-test for one contrast, returning a tidy table joined back to metadata
#'
#' Log2-transforms the intensity columns, fits `lmFit` -> `contrasts.fit` -> `eBayes`,
#' and returns `topTable(number = Inf, adjust.method = "BH")` as a tibble with the
#' identifier and metadata columns restored.
#'
#' @param data            data frame with one row per feature
#' @param id_col          name of the identifier column (e.g. "Protein.ID")
#' @param metadata_cols   character vector of columns to carry through
#' @param intensity_cols  character vector of intensity columns (untransformed)
#' @param design_matrix   model matrix
#' @param contrast_matrix contrast matrix
#' @return tibble: id, metadata..., logFC, AveExpr, t, P.Value, adj.P.Val, B
run_limma_DE <- function(data, id_col, metadata_cols, intensity_cols,
                         design_matrix, contrast_matrix) {

  log2_data <- data %>%
    dplyr::mutate(dplyr::across(dplyr::all_of(intensity_cols), ~ log2(.x)))

  data_matrix <- log2_data %>%
    dplyr::select(dplyr::all_of(intensity_cols)) %>%
    as.matrix()

  rownames(data_matrix) <- data[[id_col]]

  fit <- limma::lmFit(data_matrix, design_matrix)
  fit_contrast <- limma::contrasts.fit(fit, contrast_matrix)
  fit_contrast <- limma::eBayes(fit_contrast)

  top_table <- limma::topTable(fit_contrast, number = Inf, adjust.method = "BH")

  result <- tibble::as_tibble(top_table)
  result[[id_col]] <- rownames(top_table)

  metadata <- data %>%
    dplyr::select(dplyr::all_of(c(id_col, metadata_cols)))

  result %>%
    dplyr::left_join(metadata, by = id_col) %>%
    dplyr::select(dplyr::all_of(c(id_col, metadata_cols)),
                  logFC, AveExpr, t, P.Value, adj.P.Val, B)
}

#' Print a one-line up/down summary for a DE table
summarize_DE <- function(de_result, name, fc_threshold = 0.5, pval_threshold = 0.05) {
  sig_up   <- de_result %>%
    dplyr::filter(logFC >  fc_threshold & adj.P.Val < pval_threshold) %>% nrow()
  sig_down <- de_result %>%
    dplyr::filter(logFC < -fc_threshold & adj.P.Val < pval_threshold) %>% nrow()
  total <- nrow(de_result)

  cat(sprintf("%s: %d total, %d up, %d down (|logFC| > %g, adj.P.Val < %g)\n",
              name, total, sig_up, sig_down, fc_threshold, pval_threshold))
}

#' Label each feature "up" / "down" / "ns"
#'
#' @param id_col identifier column to return alongside the label. The OGlycoTM original
#'   hard-coded `Protein.ID`; parameterised here so site-level tables work too.
classify_DE <- function(de_result, fc_threshold = 0.5, pval_threshold = 0.05,
                        id_col = "Protein.ID") {
  de_result %>%
    dplyr::mutate(
      DE_status = dplyr::case_when(
        logFC >  fc_threshold & adj.P.Val < pval_threshold ~ "up",
        logFC < -fc_threshold & adj.P.Val < pval_threshold ~ "down",
        TRUE ~ "ns"
      )
    ) %>%
    dplyr::select(dplyr::all_of(id_col), DE_status)
}
