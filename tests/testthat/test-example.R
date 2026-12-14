test_that("the synthetic marker table and its CSV copy agree", {
  csv <- system.file("extdata", "pbmc_markers.csv", package = "scMarkerViz",
                     mustWork = TRUE)
  expect_equal(utils::read.csv(csv), pbmc_markers)
  expect_identical(names(pbmc_markers),
                   c("gene", "cluster", "avg_log2FC", "p_val", "p_val_adj"))
  expect_identical(unique(pbmc_markers$cluster),
                   c("CD4 T", "CD8 T", "NK", "B", "Monocyte", "DC"))
  expect_identical(nrow(pbmc_markers), 1200L)
  expect_identical(anyDuplicated(pbmc_markers[c("cluster", "gene")]), 0L)
})

test_that("the example uses a shared gene set and within-group BH adjustment", {
  genes <- unique(pbmc_markers$gene)
  expect_length(genes, 200L)
  for (group in split(pbmc_markers, pbmc_markers$cluster)) {
    expect_setequal(group$gene, genes)
    expect_equal(group$p_val_adj, stats::p.adjust(group$p_val, method = "BH"))
    hits <- group$avg_log2FC[group$p_val_adj <= 0.05]
    expect_gte(sum(hits >= 0.25), 3)
    expect_gte(sum(hits <= -0.25), 3)
  }
})
