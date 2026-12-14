test_that("infinite P values are invalid in either column", {
  for (column in c("p_val", "p_val_adj")) {
    for (value in c(-Inf, Inf)) {
      x <- example_markers
      x[[column]][1] <- value
      expect_error(marker_effect_plot(x), class = "scMarkerViz_invalid_p_value")
    }
  }
})

test_that("whitespace-only keys are dropped while internal spaces are retained", {
  x <- example_markers
  x$gene[1] <- " \t"
  x$cluster[2] <- "\u3000"
  x$cluster[3] <- "CD4 T"
  expect_warning(
    result <- scMarkerViz:::normalize_marker_data(x, NULL, NULL, NULL, NULL, NULL, "p_adjust"),
    "Removed 2 row"
  )
  expect_equal(nrow(result), nrow(x) - 2L)
  expect_true("CD4 T" %in% result$.smv_group)
})

test_that("column mappings are unambiguous and select a single vector", {
  for (key in list(1, "", NA_character_, character(), c("gene", "cluster"))) {
    expect_error(marker_effect_plot(example_markers, gene = key),
                 class = "scMarkerViz_invalid_column")
  }
  x <- example_markers
  x$gene <- as.list(x$gene)
  expect_error(marker_effect_plot(x), class = "scMarkerViz_invalid_column")
  names(x)[2] <- "gene"
  expect_error(marker_effect_plot(x), class = "scMarkerViz_ambiguous_column")
})

test_that("custom requests require non-empty marker and group names", {
  invalid <- list(
    character(), "  ", c("gene1", NA_character_), list(), list(T = character()),
    list(T = list("gene1")), list(" " = "gene1"),
    data.frame(group = character(), gene = character()),
    data.frame(group = NA_character_, gene = "gene1")
  )
  for (request in invalid) {
    expect_error(
      marker_effect_plot(example_markers, label = "custom", label_genes = request),
      class = "scMarkerViz_invalid_labels"
    )
  }
  expect_error(marker_effect_plot(example_markers, label = "custom", label_n = 0),
               class = "scMarkerViz_missing_labels")
})

rank_example <- function(x, by = "effect", mode = "p_adjust") {
  data <- scMarkerViz:::normalize_marker_data(x, NULL, NULL, NULL, NULL, NULL, mode)
  data <- scMarkerViz:::classify_markers(data, 0.25, 0.05, mode)
  scMarkerViz:::select_marker_labels(
    data, data, "top", 2, by, "all", "both", NULL, "warn", mode
  )
}

test_that("duplicate hits take only one top slot per group and direction", {
  x <- example_markers[c(1, 2, 5, 6), ]
  x <- rbind(x, transform(x[c(1, 4), ], avg_log2FC = c(-2, 2)))
  labels <- rank_example(x)
  expect_setequal(labels$.smv_gene, c("gene1", "gene2", "gene5", "gene6"))
  expect_equal(sort(labels$.smv_effect), c(-2, -0.7, 0.8, 2))
})

test_that("missing P values are ineligible only when ranking by that P value", {
  x <- example_markers[c(5, 6), ]
  x$p_val_adj[1] <- NA_real_
  expect_equal(rank_example(x, "significance")$.smv_gene, "gene6")
  expect_equal(nrow(rank_example(x, "significance", "p_value")), 2)
  expect_equal(nrow(rank_example(x)), 2)
})
