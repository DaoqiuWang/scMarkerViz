#' Split a marker effect plot across pages
#'
#' Divide an ordered set of groups into consecutive pages. Group colors,
#' the effect axis and the continuous effect color scale are shared across
#' pages. Each plot can be edited and printed independently.
#'
#' @param data A differential expression table, as in [marker_effect_plot()].
#' @param groups_per_page Positive integer giving the maximum number of
#'   groups per page.
#' @param ... Named arguments to [marker_effect_plot()], including column
#'   mappings, `layout`, `show` and label options.
#' @param group_order Complete group order before pagination. Defaults to
#'   first appearance in the valid data.
#' @param effect_limits Optional two-number zoom applied to every page.
#'   By default the range covers zero and all valid effects, even if some
#'   are hidden by `show`.
#' @param group_palette Group colors, named or in the full group order.
#' @param group Optional group column name, as in [marker_effect_plot()].
#'
#' @details Custom labels are checked against all valid rows once. With
#'   `show = "significant"`, groups keep their original slots. Entirely
#'   empty pages are skipped. If no page contains a point, an error is raised.
#' @return A list of ggplot objects in page order.
#' @examples
#' pages <- marker_effect_pages(pbmc_markers, groups_per_page = 3,
#'                              layout = "horizontal", color_by = "group")
#' pages[[1]]
#'
#' # Print one plot per PDF page.
#' path <- tempfile(fileext = ".pdf")
#' grDevices::pdf(path, width = 9, height = 5)
#' for (page in pages) print(page)
#' grDevices::dev.off()
#' @export
marker_effect_pages <- function(data, groups_per_page = 8L, ...,
                                group_order = NULL, effect_limits = NULL,
                                group_palette = NULL, group = NULL) {
  if (!is.numeric(groups_per_page) || length(groups_per_page) != 1L ||
      !is.finite(groups_per_page) || groups_per_page < 1 ||
      groups_per_page != floor(groups_per_page)) {
    .smv_abort("`groups_per_page` must be a positive integer.", "scMarkerViz_invalid_option")
  }
  args <- list(...)
  if (length(args) && !rlang::is_named(args)) {
    .smv_abort("Name all plotting arguments in `...`.", "scMarkerViz_invalid_option")
  }
  # An explicit `group` formal prevents partial matching to groups_per_page.
  args$group <- group
  valid <- normalize_marker_data(
    data, args[["gene"]], group, args[["effect"]],
    args[["p_value"]], args[["p_adjust"]], args[["significance_by"]] %||% "p_adjust"
  )
  groups <- validate_group_order(valid, group_order)
  colors <- resolve_group_palette(groups, group_palette)
  args$point_alpha <- args[["point_alpha"]] %||% automatic_point_alpha(valid)
  bounds <- range(0, valid$.smv_effect)
  if (diff(bounds) == 0) bounds <- c(-1, 1)
  if (is.null(effect_limits)) effect_limits <- bounds + c(-1, 1) * 0.06 * diff(bounds)

  custom <- identical(args[["label"]], "custom")
  if (custom) {
    missing <- rlang::arg_match0(args[["missing_labels"]] %||% "warn",
                                c("warn", "ignore", "error"))
    selected <- select_marker_labels(valid, label = "custom",
                                     label_genes = args[["label_genes"]],
                                     missing_labels = missing)
    labels <- data.frame(group = selected$.smv_group, gene = selected$.smv_gene)
  }

  page_id <- ceiling(seq_along(groups) / groups_per_page)
  rows <- split(valid$.smv_row_id, page_id[match(valid$.smv_group, groups)])
  pages <- lapply(seq_along(rows), function(i) {
    current <- groups[page_id == i]
    opts <- args
    if (custom) {
      opts$label_genes <- labels[labels$group %in% current, , drop = FALSE]
      if (!nrow(opts$label_genes)) opts$label <- "none"
    }
    opts$data <- data[rows[[i]], , drop = FALSE]
    opts$group_order <- current
    opts$group_palette <- colors[current]
    opts$effect_limits <- effect_limits
    plot <- tryCatch(do.call(marker_effect_plot, opts),
                     scMarkerViz_empty_plot = function(e) NULL)
    if (!is.null(plot) && identical(opts[["color_by"]], "effect")) {
      # Share the domain without replacing the user's gradient or guide.
      scale <- plot$scales$get_scales("colour")
      scale$limits <- bounds
    }
    plot
  })
  pages <- Filter(Negate(is.null), pages)
  if (!length(pages)) {
    .smv_abort("No markers satisfy the requested display criteria.", "scMarkerViz_empty_plot")
  }
  pages
}
