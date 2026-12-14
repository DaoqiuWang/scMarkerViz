# Run from the package root with Rscript --vanilla data-raw/pbmc_markers.R.
# A plotting fixture only. No cells, counts or test results were used.
set.seed(2718, kind = "Mersenne-Twister", normal.kind = "Inversion",
         sample.kind = "Rejection")

# Anchor both tails with familiar names so label examples are easy to read.
# All values, including the direction of each contrast, are illustrative.
anchors <- list(
  "CD4 T" = c(IL7R = 3.52, CCR7 = 3.04, LTB = 2.61,
              GNLY = -2.94, S100A8 = -2.52, LYZ = -2.13),
  "CD8 T" = c(CD8A = 3.17, CCL5 = 2.76, CD8B = 2.38,
              MS4A1 = -3.46, LYZ = -2.89, CD74 = -2.47),
  "NK" = c(NKG7 = 3.91, GNLY = 3.28, PRF1 = 2.79,
           CCR7 = -2.73, CD79A = -2.34, CD3D = -2.01),
  "B" = c(MS4A1 = 3.73, CD79A = 3.19, CD74 = 2.54,
          NKG7 = -3.64, FCN1 = -3.09, CD8A = -2.49),
  "Monocyte" = c(LYZ = 4.21, S100A8 = 3.59, FCN1 = 2.92,
                 IL7R = -3.22, CD3D = -2.71, CCL5 = -2.28),
  "DC" = c(FCER1A = 3.34, CD1C = 2.82, CLEC10A = 2.42,
           PRF1 = -3.05, CD8B = -2.47, MS4A1 = -2.11)
)

# Interleave simulated IDs with the symbols when spreading points by name.
symbols <- unique(unlist(lapply(anchors, names)))
ids <- seq_len(200L - length(symbols))
genes <- c(symbols, sprintf("%s_SIM%03d", rep_len(LETTERS, length(ids)), ids))

simulate_group <- function(group) {
  fixed <- anchors[[group]]
  n <- length(genes)
  # A central cloud with broader shoulders. Smoothly taper the tails below
  # the anchor genes so there is no pile-up of points at a clipping limit.
  shoulder <- runif(n) < runif(1, 0.24, 0.39)
  shift <- sample(c(-1, 1), n, replace = TRUE) * shoulder * runif(1, 0.85, 1.25)
  x <- rnorm(n, shift, runif(1, 0.38, 0.52))
  bound <- ifelse(x > 0, min(fixed[fixed > 0]), -max(fixed[fixed < 0]))
  effect <- round(bound * tanh(x / bound), 4)
  effect[match(names(fixed), genes)] <- fixed

  # Raw values are synthetic. Apply Benjamini-Hochberg within each group.
  se <- runif(n, 0.17, 0.53)
  p <- signif(2 * pnorm(-abs(effect / se)), 8)
  result <- data.frame(gene = genes, cluster = group, avg_log2FC = effect,
                       p_val = p, p_val_adj = p.adjust(p, method = "BH"))
  result[order(-abs(effect)), ]
}

pbmc_markers <- do.call(rbind, lapply(names(anchors), simulate_group))
rownames(pbmc_markers) <- NULL
dir.create("data", showWarnings = FALSE)
dir.create("inst/extdata", showWarnings = FALSE, recursive = TRUE)
save(pbmc_markers, file = "data/pbmc_markers.rda", compress = "xz", version = 3)
write.csv(pbmc_markers, "inst/extdata/pbmc_markers.csv", row.names = FALSE,
          eol = "\n")
