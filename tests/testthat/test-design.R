test_that("density keeps effect values and is stable under reordering", {
  sample <- pbmc_markers[1:400, ]
  a <- marker_effect_plot(sample, label = "none")
  b <- marker_effect_plot(sample[400:1, ], group_order = c("CD4 T", "CD8 T"),
                          label = "none", seed = 55)
  expect_equal(a$data$.smv_effect, sample$avg_log2FC)
  expect_equal(a$data$.smv_x, rev(b$data$.smv_x))
  expect_lte(max(abs(a$data$.smv_x - a$data$.smv_group_position)), 0.4)
  constant <- transform(example_markers, avg_log2FC = 0)
  expect_true(all(is.finite(marker_effect_plot(constant)$data$.smv_x)))
  expect_equal(marker_effect_plot(constant[1, ])$data$.smv_x, 1)
  expect_no_warning(ggplot2::ggplotGrob(marker_effect_plot(
    example_markers, spread_by = "direction", label = "none"
  )))
})

test_that("label wrapping preserves keys and supports unbroken names", {
  x <- example_markers
  x$cluster[x$cluster == "T"] <- "Central memory T"
  x$cluster[x$cluster == "B"] <- "ABCDEFGH"
  plot <- marker_effect_plot(x, group_label_wrap = 7, label = "custom",
                             label_genes = list("Central memory T" = "gene1"))
  expect_identical(levels(plot$data$.smv_group), unique(x$cluster))
  expect_equal(plot$scales$get_scales("x")$labels, c("Central\nmemory\nT", "ABCDEFG\nH", "Mono"))
  expect_equal(scMarkerViz:::wrap_group_names(c("A\nB", "CD4 T"), NULL), c("A\nB", "CD4 T"))
  expect_equal(scMarkerViz:::wrap_group_names("\u4e2d\u5fc3\u8bb0\u5fc6", 4),
               "\u4e2d\u5fc3\n\u8bb0\u5fc6")
  expect_error(marker_effect_plot(x, group_label_wrap = 0), class = "scMarkerViz_invalid_option")
  expect_error(marker_effect_plot(x, band_size_mm = NA_real_), class = "scMarkerViz_invalid_option")
})

get_band <- function(p) {
  table <- ggplot2::ggplotGrob(p)
  panel <- table$grobs[[which(table$layout$name == "panel")]]
  panel$children[[which(vapply(panel$children, inherits, logical(1), "smv_band"))]]
}

test_that("band dimensions are physical and independent of limits and cutoff", {
  for (layout in c("vertical", "horizontal")) {
    for (span in c(5, 50)) {
      plot <- marker_effect_plot(
        example_markers, layout = layout, group_band = TRUE, band_size_mm = 13,
        effect_limits = c(-span, span), effect_cutoff = span / 50, label = "none"
      )
      grob <- get_band(plot)
      size <- if (layout == "vertical") grob$box$height else grob$box$width
      expect_true(all(grid::unitType(size) == "mm"))
      expect_equal(as.numeric(size), rep(13, 3))
      expect_length(grid::makeContent(grob)$children, 2)
    }
  }
  old <- marker_effect_plot(example_markers, group_band = TRUE, band_size_mm = NULL)
  expect_true(all(grid::unitType(get_band(old)$box$height) == "native"))
  crop <- marker_effect_plot(example_markers, group_band = TRUE, effect_limits = c(1, 2))
  expect_equal(crop$scales$get_scales("x")$labels, unique(example_markers$cluster))
})

test_that("label options override defaults and empty groups are safe", {
  x <- example_markers
  x$p_val_adj[x$cluster == "T"] <- 1
  p <- marker_effect_plot(x, show = "significant", label_n = 1, size = 4,
                          max.overlaps = 6, color = "navy", segment.colour = "grey60")
  expect_no_warning(ggplot2::ggplotGrob(p))
  expect_equal(levels(p$data$.smv_group), unique(x$cluster))
  expect_error(marker_effect_plot(x, group_background = NA), class = "scMarkerViz_invalid_option")
  expect_error(marker_effect_plot(x, base_size = 0), class = "scMarkerViz_invalid_option")
})

test_that("all five color modes and original layouts can be drawn", {
  for (mode in c("status", "significance", "direction", "effect", "group")) {
    p <- marker_effect_plot(example_markers, color_by = mode,
                            point_layout = "spread", label = "none")
    expect_no_warning(ggplot2::ggplotGrob(p))
  }
  set.seed(941)
  before <- .Random.seed
  a <- marker_effect_plot(example_markers, point_layout = "jitter", label = "none")
  expect_identical(.Random.seed, before)
  b <- marker_effect_plot(example_markers, point_layout = "jitter", label = "none")
  expect_equal(a$data$.smv_x, b$data$.smv_x)
})
