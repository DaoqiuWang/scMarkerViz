test_that("pagination respects custom columns, global group order and palette", {
  x <- example_markers[1:3]
  names(x) <- c("id", "cell", "value")
  pages <- marker_effect_pages(
    x, 2, gene = "id", group = "cell", effect = "value", significance_by = "none",
    group_order = c("Mono", "T", "B"), group_palette = c("navy", "coral", "plum"),
    color_by = "group", label = "none", layout = "horizontal", effect_limits = c(-2, 3)
  )
  expect_length(pages, 2)
  expect_equal(levels(pages[[1]]$data$.smv_group), c("Mono", "T"))
  expect_equal(levels(pages[[2]]$data$.smv_group), "B")
  for (p in pages) {
    expect_s3_class(p, "ggplot")
    expect_equal(p$coordinates$limits$y, c(-2, 3))
  }
  scale <- ggplot2::ggplot_build(pages[[2]])$plot$scales$get_scales("colour")
  expect_equal(unname(scale$map("B")), "plum")
})

test_that("effect and gradient limits match even when groups have different ranges", {
  x <- example_markers
  x$avg_log2FC[1] <- -5
  x$avg_log2FC[18] <- 9
  pages <- marker_effect_pages(x, 1, color_by = "effect")
  for (p in pages) {
    expect_equal(p$coordinates$limits$y, pages[[1]]$coordinates$limits$y)
    scale <- ggplot2::ggplot_build(p)$plot$scales$get_scales("colour")
    expect_equal(scale$get_limits(), c(-5, 9))
  }
})

test_that("custom labels are checked globally and drawn on the matching pages", {
  for (genes in list(c("gene1", "gene18"), list(T = "gene1", Mono = "gene18"),
                     data.frame(group = c("T", "Mono"), gene = c("gene1", "gene18")))) {
    pages <- marker_effect_pages(example_markers, 1, label = "custom",
                                 label_genes = genes, missing_labels = "error")
    labels <- lapply(pages, function(p) {
      layers <- Filter(function(l) inherits(l$geom, "GeomTextRepel"), p$layers)
      unlist(lapply(layers, function(l) l$data$.smv_gene), use.names = FALSE)
    })
    expect_equal(labels, list("gene1", NULL, "gene18"))
  }
  expect_error(marker_effect_pages(example_markers, 1, label = "custom",
                                   label_genes = list(T = "gene18"), missing_labels = "error"),
               class = "scMarkerViz_missing_labels")
})

test_that("invalid rows are reported once and empty pages are omitted", {
  x <- example_markers
  x$gene[1] <- NA_character_
  x$p_val_adj[x$cluster == "B"] <- 1
  expect_warning(pages <- marker_effect_pages(x, 1, show = "significant"), "Removed 1")
  expect_equal(vapply(pages, function(p) levels(p$data$.smv_group), character(1)),
               c("T", "Mono"))
  expect_error(marker_effect_pages(example_markers, 1, show = "significant",
                                   effect_cutoff = 10), class = "scMarkerViz_empty_plot")
  for (n in list(0, 1.5, NA_real_, Inf, c(1, 2), "3")) {
    expect_error(marker_effect_pages(example_markers, n), class = "scMarkerViz_invalid_option")
  }
})
