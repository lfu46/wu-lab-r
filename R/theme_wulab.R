# Shared figure styling for Wu lab plots.
#
# Palettes lifted from OGlycoTM/data_analysis/data_source.R (NPG-derived). Arial + PDF
# fonttype-42-equivalent output is the house standard; see save_figure() below.

#' NPG-style categorical palette used across OGlycoTM figures
wulab_palette <- c("#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", "#8491B4")

#' Glycan-type colours (O-GlcNAc salmon, O-GalNAc blue)
colors_glycan <- c("O-GlcNAc" = "#F39B7F", "O-GalNAc" = "#4DBBD5")

#' Cell-line colours
colors_cell <- c("HEK293T" = "#4DBBD5", "HepG2" = "#F39B7F", "Jurkat" = "#00A087")

#' AlphaFold pLDDT confidence colours (hex form of the PyMOL values)
colors_plddt <- c(very_high = "#0053D6", high = "#65CBF3",
                  low = "#FFDB13", very_low = "#FF7D45")

#' Minimal ggplot2 theme in Arial
#'
#' @param base_size base font size in pt
theme_wulab <- function(base_size = 10) {
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      text            = ggplot2::element_text(family = "Arial"),
      panel.grid      = ggplot2::element_blank(),
      strip.background = ggplot2::element_blank(),
      legend.key      = ggplot2::element_blank()
    )
}

#' Save a plot as PDF + PNG at the house settings
#'
#' PDF keeps text editable; PNG is rendered at 600 dpi. EMF is deliberately NOT produced --
#' devEMF on macOS renders text as polygons and rasterises rotated elements, so the lab
#' delivers TIFF/PDF and edits the source rather than the exported figure.
#'
#' @param plot     a ggplot object
#' @param path_stem output path without extension
save_figure <- function(plot, path_stem, width = 7, height = 5, dpi = 600) {
  ggplot2::ggsave(paste0(path_stem, ".pdf"), plot,
                  width = width, height = height, device = grDevices::cairo_pdf)
  ggplot2::ggsave(paste0(path_stem, ".png"), plot,
                  width = width, height = height, dpi = dpi)
  invisible(path_stem)
}
