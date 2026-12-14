#' Synthetic marker effects for six immune cell groups
#'
#' A plotting example inspired by peripheral blood mononuclear cells (PBMCs).
#' All effects and P values are simulated. Selected gene names were deliberately
#' placed at the ends of each distribution to demonstrate labeling. The table
#' contains no measurements and should not be used for biological inference.
#'
#' @format A data frame with 1,200 rows and 5 columns. Each group has the same
#'   200 gene names, ordered by decreasing absolute effect within the group.
#'   \describe{
#'     \item{gene}{Gene symbol or a synthetic identifier containing `_SIM`.}
#'     \item{cluster}{Group name: CD4 T, CD8 T, NK, B, Monocyte or DC.}
#'     \item{avg_log2FC}{Simulated signed log2 fold change.}
#'     \item{p_val}{Synthetic two-sided P value.}
#'     \item{p_val_adj}{Benjamini-Hochberg adjustment of `p_val` within each
#'       group of 200 genes.}
#'   }
#' @source Generated with seed 2718 by `data-raw/pbmc_markers.R` in the source
#'   repository. A CSV copy is available with
#'   `system.file("extdata", "pbmc_markers.csv", package = "scMarkerViz")`.
#' @examples
#' head(pbmc_markers)
#' marker_effect_plot(pbmc_markers, label_n = 1)
#' @seealso [marker_effect_plot()]
"pbmc_markers"
