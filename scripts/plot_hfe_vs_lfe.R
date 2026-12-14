#!/usr/bin/env Rscript
# Retains the original CSV workflow, including output names, with no local paths.
# Rscript scripts/plot_hfe_vs_lfe.R HFE_vs_LFE_overall_all_DEGs.csv output
# With no input, run the synthetic example. Install scMarkerViz >= 0.2.0 first.
library(scMarkerViz)

args <- commandArgs(trailingOnly = TRUE)
demo <- !length(args)
output_dir <- if (length(args) >= 2L) args[[2L]] else "output"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
markers <- if (demo) pbmc_markers else utils::read.csv(args[[1L]], check.names = FALSE)
prefix <- if (demo) "pbmc" else "HFE_vs_LFE"
title <- if (demo) "Simulated marker effects" else "HFE vs LFE"
pages <- marker_effect_pages(
  markers, groups_per_page = 8, layout = "vertical", label_n = 2,
  group_label_wrap = 12, group_band = FALSE
)
horizontal <- marker_effect_pages(
  markers, groups_per_page = 10, layout = "horizontal", label_n = 1,
  group_label_wrap = 24, group_band = FALSE
)

save_pages <- function(plots, direction) {
  path <- file.path(output_dir, paste0(prefix, "_marker_effect_", direction))
  grDevices::cairo_pdf(paste0(path, ".pdf"), width = 12, height = 8)
  on.exit(grDevices::dev.off())
  for (i in seq_along(plots)) {
    plot <- plots[[i]] + ggplot2::labs(
      title = title, y = "Average log2 fold change",
      caption = if (length(plots) > 1) sprintf("Page %d of %d", i, length(plots))
    )
    print(plot)
    if (direction == "vertical") {
      suffix <- if (length(plots) > 1) sprintf("-%02d", i) else ""
      ggplot2::ggsave(paste0(path, suffix, ".png"), plot, width = 12, height = 8,
                      units = "in", dpi = 300, bg = "white")
    }
  }
  message("Wrote ", path, ".pdf")
}
save_pages(pages, "vertical")
save_pages(horizontal, "horizontal")
