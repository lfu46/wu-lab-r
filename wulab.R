# wu-lab-r -- shared R helpers for Wu lab proteomics analysis.
#
# Load with:
#     source("/Users/longpingfu/Downloads/wu-lab-r/wulab.R")
#
# Deliberately a plain sourceable module, not an R package: every consumer is a analysis
# script run interactively or with Rscript, and a package would add a build/install step
# for no benefit. If it ever needs namespacing, the R/ layout is already package-shaped.

.wulab_dir <- file.path(
  dirname(normalizePath(sys.frame(1)$ofile %||% "wulab.R", mustWork = FALSE)), "R"
)

# `%||%` is not in base R before 4.4, so define it if absent.
if (!exists("%||%")) `%||%` <- function(a, b) if (is.null(a)) b else a

# Fall back to a path relative to this file when sourced without ofile (e.g. from Rscript -e).
if (!dir.exists(.wulab_dir)) {
  .wulab_dir <- file.path("/Users/longpingfu/Downloads/wu-lab-r", "R")
}

for (.f in sort(list.files(.wulab_dir, pattern = "[.]R$", full.names = TRUE))) {
  source(.f)
}
rm(.f, .wulab_dir)

message("wu-lab-r loaded: ",
        paste(c("filter_zero_na", "normalize_intensity", "run_limma_DE",
                "summarize_DE", "classify_DE", "theme_wulab", "save_figure"),
              collapse = ", "))
