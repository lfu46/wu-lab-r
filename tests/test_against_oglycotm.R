# R module gate: the extracted helpers must reproduce the PUBLISHED normalization and limma
# output exactly, before any caller is switched over to them.
suppressPackageStartupMessages({
  library(tidyverse); library(edgeR); library(limma)
})
source("/Users/longpingfu/Downloads/wu-lab-r/wulab.R")

BASE <- "/Volumes/Expansion/Longping/OGlycoTM/data_source/"
if (!dir.exists(BASE)) BASE <- "/Volumes/cos-lab-rwu60/Longping/OGlycoTM_Final_Version/data_source/"
cat("data root:", BASE, "\n\n")

intensity_cols <- c("Intensity.Tuni_1", "Intensity.Tuni_2", "Intensity.Tuni_3",
                    "Intensity.Ctrl_4", "Intensity.Ctrl_5", "Intensity.Ctrl_6")

ok <- TRUE
for (cell in c("HEK293T", "HepG2", "Jurkat")) {
  quant <- read_csv(paste0(BASE, "quantification/OGlcNAc_protein_quant_", cell, ".csv"),
                    show_col_types = FALSE)
  ref   <- read_csv(paste0(BASE, "normalization/OGlcNAc_protein_norm_", cell, ".csv"),
                    show_col_types = FALSE)

  mine <- quant |>
    filter_zero_na(intensity_cols) |>
    normalize_intensity(intensity_cols)

  # compare the normalized columns the pipeline actually consumes downstream
  cols <- c(paste0(intensity_cols, "_sl"), paste0(intensity_cols, "_sl_tmm"))
  same_rows <- nrow(mine) == nrow(ref)
  maxdiff <- NA
  if (same_rows && all(cols %in% names(ref))) {
    a <- as.matrix(mine[, cols]); b <- as.matrix(ref[, cols])
    # RELATIVE tolerance: the reference CSV stores ~7 significant digits, so intensities of
    # order 1e6 round-trip with ~1e-7 absolute error. That is the file format, not the maths.
    maxdiff <- max(abs(a - b) / pmax(abs(b), 1), na.rm = TRUE)
  }
  pass <- same_rows && !is.na(maxdiff) && maxdiff < 1e-9
  ok <- ok && pass
  cat(sprintf("  %-8s rows %d vs %d   max|diff| = %s   %s\n",
              cell, nrow(mine), nrow(ref),
              format(maxdiff, digits = 3), if (pass) "PASS" else "FAIL"))
}

# limma: reproduce the stored protein-level DE table for one cell type
Experiment_Model <- model.matrix(~ 0 + factor(c(1, 1, 1, 2, 2, 2)))
colnames(Experiment_Model) <- c("Tuni", "Ctrl")
Contrast_Matrix <- makeContrasts(Tuni_vs_Ctrl = Tuni - Ctrl, levels = Experiment_Model)

norm <- read_csv(paste0(BASE, "normalization/OGlcNAc_protein_norm_HEK293T.csv"),
                 show_col_types = FALSE)
ref_de <- read_csv(paste0(BASE, "differential_analysis/OGlcNAc_protein_DE_HEK293T.csv"),
                   show_col_types = FALSE)

# differential_analysis.R runs limma on the SL+TMM-normalized columns, not the raw ones.
de_intensity_cols <- paste0(intensity_cols, "_sl_tmm")

mine_de <- run_limma_DE(
  data = norm, id_col = "Protein.ID",
  metadata_cols = c("Entry.Name", "Gene", "Protein.Description"),
  intensity_cols = de_intensity_cols,
  design_matrix = Experiment_Model, contrast_matrix = Contrast_Matrix
)

j <- inner_join(select(mine_de, Protein.ID, logFC_new = logFC, adjP_new = adj.P.Val),
                select(ref_de,  Protein.ID, logFC_ref = logFC, adjP_ref = adj.P.Val),
                by = "Protein.ID")
d_lfc <- max(abs(j$logFC_new - j$logFC_ref), na.rm = TRUE)
d_p   <- max(abs(j$adjP_new  - j$adjP_ref),  na.rm = TRUE)
pass_de <- nrow(j) == nrow(ref_de) && d_lfc < 1e-9 && d_p < 1e-9
ok <- ok && pass_de
cat(sprintf("\n  limma   matched %d/%d rows   max|dlogFC| = %s  max|dadjP| = %s   %s\n",
            nrow(j), nrow(ref_de), format(d_lfc, digits = 3), format(d_p, digits = 3),
            if (pass_de) "PASS" else "FAIL"))

cat("\nR MODULE GATE:", if (ok) "PASS" else "FAIL", "\n")
quit(status = if (ok) 0 else 1)
