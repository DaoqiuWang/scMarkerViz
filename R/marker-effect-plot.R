#' Plot signed marker effects across cell groups
#'
#' One point represents one row of a differential expression table. The
#' effect axis shows the supplied values without transformation. The other
#' axis separates groups. The default width follows local point density.
#'
#' @param data A non-empty data frame. Try [pbmc_markers].
#' @param gene,group,effect,p_value,p_adjust Column names as strings. When
#'   omitted, common column names are detected. See Details.
#' @param effect_cutoff Minimum absolute effect (inclusive).
#' @param significance_cutoff Largest accepted P value (inclusive).
#' @param significance_by Use adjusted P values, raw P values or only the
#'   effect threshold. Missing P values fail a requested P-value filter.
#' @param show Show all valid rows or just rows passing both active filters.
#' @param color_by Distinguish signed hits (`"status"`), effect signs,
#'   significance, groups or continuous effect.
#' @param label Automatically select markers, supply custom genes or omit labels.
#' @param label_n Maximum automatic labels per group **and direction**.
#' @param label_by Rank by decreasing absolute effect or increasing selected
#'   P value. The latter requires a P-value mode.
#' @param label_from Consider significant rows, displayed rows or all valid
#'   rows. Choosing `"all"` can label markers hidden by `show`.
#' @param label_direction Directions eligible for automatic labels.
#' @param label_genes For `label = "custom"`, a character vector across all
#'   groups, a list named by group, or a data frame with `group` and `gene`
#'   columns. Custom labels are looked up in all valid rows.
#' @param missing_labels Warn, ignore or error if requested genes are absent.
#' @param group_order Each observed group once. Defaults to first appearance.
#'   Horizontal layouts read from bottom to top.
#' @param layout Vertical or horizontal effect axis.
#' @param point_layout Deterministic density-shaped placement, uniform spread
#'   by gene name, or seeded random jitter. Positions are computed before
#'   filtering with `show`.
#' @param spread_by Compute density or spread within each group or separately
#'   for each direction in a group.
#' @param spread_width Total width of density or spread placement (0 to 1).
#' @param jitter_width Maximum displacement for random jitter (0 to 0.5).
#' @param seed Seed for jitter and label placement.
#' @param point_size Point size in mm.
#' @param point_alpha Opacity from 0 to 1, or `NULL` to adapt to group size.
#' @param palette Point colors. For status use names `down`, `not_significant`,
#'   `up`. For direction use `down`, `zero`, `up`. For significance use
#'   `FALSE`, `TRUE`. For continuous effect use low and high colors.
#' @param group_palette Colors for groups and bands, named by group or supplied
#'   in group order. Used for points when `color_by = "group"`.
#' @param group_background Shade the effect range of each non-empty group.
#' @param group_band Place names on an opaque strip at zero. This can cover
#'   nearby points. Use the default axis labels to see the full distribution.
#'   If the zoom excludes zero, names automatically move to the axis.
#' @param band_size_mm Physical thickness of the group strip along the effect
#'   axis. Defaults to 12 mm vertically or 32 mm horizontally. This value is
#'   independent of `effect_cutoff` and the effect scale. Use `NULL` to span
#'   plus/minus `effect_cutoff` as in version 0.1.1.
#' @param group_label_wrap Approximate display width for wrapping group names.
#'   Set `NULL` to keep the supplied line breaks only. Original group keys
#'   remain unchanged. Within a band, text is reduced uniformly if necessary.
#'   For many groups, see [marker_effect_pages()].
#' @param effect_limits Two increasing numbers for a Cartesian zoom.
#' @param group_label_angle Rotation in degrees. If omitted, crowded vertical
#'   axis labels are angled automatically. Use 0 to keep them horizontal.
#' @param group_label_size Group text size in mm.
#' @param base_size Base font size in points.
#' @param color Optional gene label color, passed to ggrepel.
#' @param ... Additional arguments for [ggrepel::geom_text_repel()], such as
#'   `size`, `box.padding`, `max.overlaps` or `segment.color`.
#'
#' @details
#' Recognized column names are:
#' * Gene: `gene`, `feature`, `symbol`, `names`.
#' * Group: `cluster`, `celltype`, `cell_type`, `group`.
#' * Effect: `avg_log2FC`, `avg_logFC`, `log2FoldChange`, `logFC`, `logfoldchanges`.
#' * Raw P: `p_val`, `pvalue`, `p_value`, `pvals`.
#' * Adjusted P: `p_val_adj`, `padj`, `p_adjust`, `FDR`, `pvals_adj`.
#'
#' Specify ambiguous columns explicitly. Only the selected P-value mode
#' requires its corresponding column. Rows with missing identifiers or
#' non-finite effects are dropped with a warning.
#'
#' @return A ggplot object. The original columns and plotting variables,
#'   including `.smv_effect` and `.smv_significant`, are in `plot$data`.
#' @examples
#' marker_effect_plot(pbmc_markers)
#' marker_effect_plot(pbmc_markers, layout = "horizontal", color_by = "effect",
#'   label = "custom", label_genes = list("CD4 T" = "IL7R", B = "MS4A1"))
#' marker_effect_plot(pbmc_markers, group_band = TRUE, show = "significant",
#'   color_by = "group", label = "none", effect_cutoff = 0.5)
#' @export
marker_effect_plot <- function(
    data,
    gene = NULL,
    group = NULL,
    effect = NULL,
    p_value = NULL,
    p_adjust = NULL,
    effect_cutoff = 0.25,
    significance_cutoff = 0.05,
    significance_by = c("p_adjust", "p_value", "none"),
    show = c("all", "significant"),
    color_by = c("status", "direction", "significance", "group", "effect"),
    label = c("top", "custom", "none"),
    label_n = 2,
    label_by = c("effect", "significance"),
    label_from = c("significant", "shown", "all"),
    label_direction = c("both", "up", "down"),
    label_genes = NULL,
    missing_labels = c("warn", "ignore", "error"),
    group_order = NULL,
    layout = c("vertical", "horizontal"),
    point_layout = c("density", "spread", "jitter"),
    spread_by = c("all", "direction"),
    spread_width = 0.8,
    jitter_width = 0.18,
    seed = 123,
    point_size = 1.5,
    point_alpha = NULL,
    palette = NULL,
    group_palette = NULL,
    group_background = TRUE,
    group_band = FALSE,
    effect_limits = NULL,
    group_label_angle = 0,
    group_label_size = 3.6,
    base_size = 12,
    ...,
    band_size_mm = if (layout[1] == "horizontal") 32 else 12,
    group_label_wrap = 12,
    color = NULL) {
  significance_by <- rlang::arg_match(significance_by)
  show <- rlang::arg_match(show)
  color_by <- rlang::arg_match(color_by)
  label <- rlang::arg_match(label)
  label_by <- rlang::arg_match(label_by)
  label_from <- rlang::arg_match(label_from)
  label_direction <- rlang::arg_match(label_direction)
  missing_labels <- rlang::arg_match(missing_labels)
  layout <- rlang::arg_match(layout)
  point_layout <- rlang::arg_match(point_layout)
  spread_by <- rlang::arg_match(spread_by)
  validate_plot_options(effect_cutoff, significance_cutoff, label_n, spread_width,
    jitter_width, seed, point_size, point_alpha, effect_limits, group_label_angle,
    group_label_size, base_size, group_background, group_band)

  for (option in c("band_size_mm", "group_label_wrap")) {
    value <- get(option)
    if (!is.null(value) && (!is.numeric(value) || length(value) != 1L ||
                            !is.finite(value) || value <= 0)) {
      .smv_abort(sprintf("`%s` must be positive and finite or NULL.", option),
                 "scMarkerViz_invalid_option")
    }
  }
  marker_data <- normalize_marker_data(data, gene, group, effect, p_value, p_adjust, significance_by)
  marker_data <- classify_markers(marker_data, effect_cutoff, significance_cutoff, significance_by)
  group_order <- validate_group_order(marker_data, group_order)
  marker_data <- compute_point_positions(marker_data, group_order, point_layout, spread_by, spread_width, jitter_width, seed)
  shown_data <- if (show == "significant") marker_data[marker_data$.smv_significant, , drop = FALSE] else marker_data
  if (nrow(shown_data) == 0L) .smv_abort("No markers satisfy the requested display criteria.", "scMarkerViz_empty_plot")

  label_data <- select_marker_labels(marker_data, shown_data, label, label_n, label_by,
    label_from, label_direction, label_genes, missing_labels, significance_by)
  group_colors <- resolve_group_palette(group_order, group_palette)
  group_data <- build_group_layout(shown_data, group_order, group_colors, effect_cutoff)
  point_alpha <- point_alpha %||% automatic_point_alpha(shown_data)
  group_labels <- wrap_group_names(group_order, group_label_wrap)
  group_band <- group_band && (!is.null(band_size_mm) || effect_cutoff > 0) &&
    (is.null(effect_limits) || (effect_limits[1] < 0 && effect_limits[2] > 0))

  if (missing(group_label_angle) && layout == "vertical" && !group_band) {
    longest <- max(nchar(unlist(strsplit(group_labels, "\n")), type = "width"))
    if (length(group_order) * (longest + 2) > 85) group_label_angle <- 55
  }
  plot <- ggplot2::ggplot(shown_data, ggplot2::aes(x = .data$.smv_x, y = .data$.smv_effect))
  if (group_background) plot <- add_group_background(plot, group_data)
  plot <- plot + ggplot2::geom_hline(yintercept = 0, colour = "#AABCC4", linewidth = 0.36)
  plot <- add_point_layer(plot, color_by, palette, group_colors, point_size, point_alpha,
                          group_band)
  if (group_band) {
    group_data$.smv_label <- group_labels
    plot <- add_group_band(plot, group_data, group_colors, group_label_angle,
                           group_label_size, band_size_mm)
  }
  if (nrow(label_data)) {
    plot <- add_marker_labels(plot, label_data, seed, effect_limits, layout, color, ...)
  }

  plot <- plot +
    ggplot2::scale_x_continuous(
      breaks = seq_along(group_order), labels = if (group_band) NULL else group_labels,
      limits = c(0.5, length(group_order) + 0.5), expand = c(0, 0)
    ) +
    ggplot2::scale_y_continuous(n.breaks = 8, expand = ggplot2::expansion(mult = 0.09)) +
    ggplot2::labs(x = NULL, y = "Effect", colour = NULL) +
    marker_theme(layout, base_size, group_label_angle, group_label_size, group_band)

  if (layout == "horizontal") {
    plot <- plot + ggplot2::coord_flip(ylim = effect_limits)
  } else if (!is.null(effect_limits)) {
    plot <- plot + ggplot2::coord_cartesian(ylim = effect_limits)
  }
  plot
}

validate_plot_options <- function(effect_cutoff, significance_cutoff, label_n,
                                  spread_width, jitter_width, seed, point_size,
                                  point_alpha, effect_limits, group_label_angle,
                                  group_label_size, base_size, group_background,
                                  group_band) {
  if (!rlang::is_bool(group_band) || !rlang::is_bool(group_background)) {
    .smv_abort("`group_background` and `group_band` must be TRUE or FALSE.", "scMarkerViz_invalid_option")
  }
  if (!is.numeric(base_size) || length(base_size) != 1L || !is.finite(base_size) || base_size <= 0) {
    .smv_abort("`base_size` must be positive and finite.", "scMarkerViz_invalid_option")
  }
  scalar_number <- function(x, nonnegative = TRUE) is.numeric(x) && length(x) == 1L && is.finite(x) && (!nonnegative || x >= 0)
  if (!scalar_number(effect_cutoff)) .smv_abort("`effect_cutoff` must be one finite non-negative number.", "scMarkerViz_invalid_option")
  if (!scalar_number(significance_cutoff) || significance_cutoff > 1) .smv_abort("`significance_cutoff` must be between 0 and 1.", "scMarkerViz_invalid_option")
  if (!scalar_number(label_n) || label_n > .Machine$integer.max || label_n != floor(label_n)) .smv_abort("`label_n` must be a non-negative integer.", "scMarkerViz_invalid_option")
  if (!scalar_number(spread_width) || spread_width > 1) .smv_abort("`spread_width` must be between 0 and 1.", "scMarkerViz_invalid_option")
  if (!scalar_number(jitter_width) || jitter_width > 0.5) .smv_abort("`jitter_width` must be between 0 and 0.5.", "scMarkerViz_invalid_option")
  if (!scalar_number(seed, FALSE) || abs(seed) > .Machine$integer.max) .smv_abort("`seed` must be one finite number.", "scMarkerViz_invalid_option")
  if (!scalar_number(point_size)) .smv_abort("`point_size` must be one finite non-negative number.", "scMarkerViz_invalid_option")
  if (!is.null(point_alpha) && (!scalar_number(point_alpha) || point_alpha > 1)) .smv_abort("`point_alpha` must be `NULL` or between 0 and 1.", "scMarkerViz_invalid_option")
  if (!is.null(effect_limits) && (!is.numeric(effect_limits) || length(effect_limits) != 2L || any(!is.finite(effect_limits)) || effect_limits[1] >= effect_limits[2])) {
    .smv_abort("`effect_limits` must be two increasing finite numbers.", "scMarkerViz_invalid_option")
  }
  if (!scalar_number(group_label_angle, FALSE)) {
    .smv_abort("`group_label_angle` must be one finite number.", "scMarkerViz_invalid_option")
  }
  if (!scalar_number(group_label_size)) {
    .smv_abort("`group_label_size` must be one finite non-negative number.", "scMarkerViz_invalid_option")
  }
}


`%||%` <- function(x, y) if (is.null(x)) y else x
