# A common visual scale for all five color modes.
resolve_group_palette <- function(groups, palette) {
  n <- length(groups)
  if (is.null(palette)) {
    colors <- c("#207683", "#3373B3", "#7259A6", "#B85275", "#C25A32", "#947223",
                "#2D8867", "#425575")
    palette <- if (n <= length(colors)) colors else grDevices::hcl.colors(n, "Dark 3")
  }
  if (!is.character(palette) || length(palette) < n) {
    .smv_abort(sprintf("`group_palette` must provide at least %d colors.", n),
               "scMarkerViz_invalid_palette")
  }
  if (!is.null(names(palette))) {
    missing <- setdiff(groups, names(palette))
    if (length(missing)) {
      .smv_abort(sprintf("`group_palette` is missing colors for: %s.", paste(missing, collapse = ", ")),
                 "scMarkerViz_invalid_palette")
    }
    return(palette[groups])
  }
  stats::setNames(palette[seq_len(n)], groups)
}

automatic_point_alpha <- function(data) {
  n <- max(table(data$.smv_group))
  if (n <= 100) 0.9 else if (n <= 500) 0.77 else if (n <= 1500) 0.48 else 0.3
}

add_point_layer <- function(plot, color_by, palette, group_colors, point_size, point_alpha,
                            group_band) {
  mapping <- switch(color_by,
    effect = ggplot2::aes(colour = .data$.smv_effect),
    group = ggplot2::aes(colour = .data$.smv_group),
    direction = ggplot2::aes(colour = .data$.smv_direction),
    significance = ggplot2::aes(colour = .data$.smv_significant),
    status = ggplot2::aes(colour = .data$.smv_status)
  )
  # Paint hits last so that the grey cloud never obscures them.
  points <- plot$data
  if (color_by %in% c("status", "significance")) {
    points <- points[order(points$.smv_significant), , drop = FALSE]
  }
  plot <- plot + ggplot2::geom_point(mapping, data = points, size = point_size,
                                     alpha = point_alpha, shape = 16)
  down <- "#007E89"
  muted <- "#BCC9D2"
  up <- "#E85D3F"
  if (color_by == "effect") {
    colors <- palette %||% c(down, up)
    if (!is.character(colors) || length(colors) < 2L) {
      .smv_abort("Continuous `palette` must contain at least two colors.",
                 "scMarkerViz_invalid_palette")
    }
    return(plot + ggplot2::scale_colour_gradient2(
      low = colors[1], mid = "#CFD8DE", high = colors[length(colors)], midpoint = 0,
      guide = ggplot2::guide_colourbar(barwidth = 12, barheight = 0.5)
    ))
  }

  colors <- switch(color_by,
    group = group_colors,
    direction = palette %||% c(down = down, zero = muted, up = up),
    significance = palette %||% c(`FALSE` = muted, `TRUE` = "#6E55A7"),
    status = palette %||% c(down = down, not_significant = muted, up = up)
  )
  titles <- switch(color_by,
    group = ggplot2::waiver(),
    direction = c(down = "Negative", zero = "Zero", up = "Positive"),
    significance = c(`FALSE` = "Below threshold", `TRUE` = "Passes thresholds"),
    status = c(down = "Down", not_significant = "Below threshold", up = "Up")
  )
  guide <- if (color_by == "group" && group_band) "none" else
    ggplot2::guide_legend(override.aes = list(size = 3, alpha = 1))
  plot + ggplot2::scale_colour_manual(values = colors, labels = titles, guide = guide)
}

add_group_background <- function(plot, groups) {
  groups <- groups[is.finite(groups$.smv_ymin), , drop = FALSE]
  pad <- 0.064 * diff(range(c(0, groups$.smv_ymin, groups$.smv_ymax)))
  plot + ggplot2::geom_rect(
    data = groups,
    ggplot2::aes(xmin = .data$.smv_xmin, xmax = .data$.smv_xmax,
                 ymin = .data$.smv_ymin - pad, ymax = .data$.smv_ymax + pad),
    inherit.aes = FALSE, fill = "#EFF4F7", alpha = 0.64, colour = NA
  )
}

add_marker_labels <- function(plot, labels, seed, effect_limits, layout, color, ...) {
  if (!is.null(effect_limits)) {
    labels <- labels[labels$.smv_effect >= effect_limits[1] &
                       labels$.smv_effect <= effect_limits[2], , drop = FALSE]
    if (!nrow(labels)) return(plot)
  }
  span <- diff(effect_limits %||% range(c(0, plot$data$.smv_effect)))
  args <- list(
    data = labels,
    mapping = ggplot2::aes(x = .data$.smv_x, y = .data$.smv_effect, label = .data$.smv_gene),
    inherit.aes = FALSE, size = 3.1, colour = color %||% "#172F45", seed = seed,
    segment.color = "#879CA9", segment.size = 0.3, min.segment.length = 0,
    max.overlaps = Inf, box.padding = 0.25, point.padding = 0.14,
    nudge_y = sign(labels$.smv_effect) * span * 0.038
  )
  # Leave the outermost label in line with each tail and fan secondary
  # labels to the sides so nearby points remain visible.
  if (layout == "vertical") {
    key <- interaction(labels$.smv_group, labels$.smv_direction, drop = TRUE)
    inner <- abs(labels$.smv_effect) < stats::ave(abs(labels$.smv_effect), key, FUN = max)
    side <- ifelse(labels$.smv_x >= labels$.smv_group_position, 1, -1)
    offset <- labels$.smv_x - labels$.smv_group_position
    # Near the edge, point back into the same lane to stay inside scale limits.
    side[abs(offset) > 0.22] <- -side[abs(offset) > 0.22]
    args$nudge_x <- ifelse(inner, side * 0.21, 0)
    args$nudge_y[inner] <- args$nudge_y[inner] * 0.4
  }
  dots <- list(...)
  if ("position" %in% names(dots)) args$nudge_x <- args$nudge_y <- NULL
  if ("segment.colour" %in% names(dots)) args$segment.color <- NULL
  args[names(dots)] <- dots
  plot + do.call(ggrepel::geom_text_repel, args)
}

marker_theme <- function(layout, base_size, angle, label_size, band) {
  ink <- "#172F45"
  soft <- "#4E677B"
  horizontal <- layout == "horizontal"
  group_text <- if (band) ggplot2::element_blank() else ggplot2::element_text(
    colour = ink, face = "bold", size = label_size * 72.27 / 25.4, angle = angle,
    hjust = if (horizontal || angle > 0) 1 else if (angle < 0) 0 else 0.5,
    vjust = if (horizontal || angle != 0) 0.5 else 1,
    margin = if (horizontal) ggplot2::margin(r = 7) else ggplot2::margin(t = 7)
  )
  effect_text <- ggplot2::element_text(colour = soft, size = base_size * 0.85)
  grid_line <- ggplot2::element_line(colour = "#E5ECEF", linewidth = 0.32)
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      text = ggplot2::element_text(colour = ink),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin = ggplot2::margin(10, 16, 10, 12),
      plot.title = ggplot2::element_text(face = "bold", size = ggplot2::rel(1.42)),
      plot.subtitle = ggplot2::element_text(colour = soft, margin = ggplot2::margin(t = 3, b = 5)),
      plot.caption = ggplot2::element_text(colour = soft, margin = ggplot2::margin(t = 10)),
      plot.title.position = "plot",
      legend.position = "top", legend.justification = "center",
      legend.margin = ggplot2::margin(b = 5),
      legend.text = ggplot2::element_text(size = ggplot2::rel(0.88)),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.x = if (horizontal) grid_line else ggplot2::element_blank(),
      panel.grid.major.y = if (horizontal) ggplot2::element_blank() else grid_line,
      axis.title = ggplot2::element_text(colour = soft, size = ggplot2::rel(0.95)),
      axis.text.x = if (horizontal) effect_text else group_text,
      axis.text.y = if (horizontal) group_text else effect_text
    )
}
