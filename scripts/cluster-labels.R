# scMarkerViz >= 0.2.0
# Run interactively or use Rscript scripts/cluster-labels.R
# Replace 'markers' below with your own differential expression table.
library(scMarkerViz)
stopifnot(utils::packageVersion("scMarkerViz") >= "0.2.0")

# Simulated layout example. The five copies deliberately repeat the same
# values to demonstrate 30 long group labels across four pages.
long_names <- c(
  "CD4 T" = "Central memory CD4 T cells", "CD8 T" = "Cytotoxic effector CD8 T cells",
  NK = "Natural killer cells", B = "Activated memory B cells",
  Monocyte = "Classical CD14+ monocytes", DC = "Conventional dendritic cells"
)
markers <- do.call(rbind, lapply(LETTERS[1:5], function(suffix) {
  x <- pbmc_markers
  x$cluster <- paste(unname(long_names[x$cluster]), suffix)
  x
}))

# The strip stays 16 mm high on every page. Use group_band = FALSE for
# axis labels when points near zero are important.
pages <- marker_effect_pages(
  markers, groups_per_page = 8,
  group_band = TRUE, band_size_mm = 16, group_label_wrap = 14,
  show = "significant", effect_cutoff = 0.8,
  color_by = "group", label_n = 1
)

# Write one vector plot per page and close the device even on a drawing error.
write_pages <- function(pages, file) {
  if (capabilities("cairo")) {
    grDevices::cairo_pdf(file, width = 12, height = 7.5)
  } else {
    grDevices::pdf(file, width = 12, height = 7.5)
  }
  on.exit(grDevices::dev.off())
  for (i in seq_along(pages)) {
    print(pages[[i]] + ggplot2::labs(
      y = "Average log2 fold change",
      caption = sprintf("Page %d of %d", i, length(pages))
    ))
  }
}
if (interactive()) print(pages[[1]])
dir.create("output", showWarnings = FALSE)
write_pages(pages, "output/cluster-labels.pdf")
