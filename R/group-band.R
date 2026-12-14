# Wrap the displayed copy only, preferring spaces and common separators.
wrap_group_names <- function(groups, width) {
  if (is.null(width)) return(groups)
  wrap_line <- function(line) {
    parts <- character()
    while (nchar(line, type = "width") > width) {
      chars <- strsplit(line, "", fixed = TRUE)[[1]]
      end <- max(1L, sum(cumsum(nchar(chars, type = "width")) <= width))
      breaks <- which(chars[seq_len(end)] %in% c(" ", "_", "-", "/"))
      if (length(breaks) && !identical(chars[end + 1L], " ")) end <- max(breaks)
      parts <- c(parts, trimws(substr(line, 1, end)))
      line <- trimws(substring(line, end + 1L))
    }
    c(parts, line)
  }
  vapply(strsplit(groups, "\n", fixed = TRUE), function(lines) {
    paste(unlist(lapply(lines, wrap_line)), collapse = "\n")
  }, character(1), USE.NAMES = FALSE)
}

band_ink <- function(colors) {
  rgb <- grDevices::col2rgb(colors, alpha = TRUE) / 255
  light <- rgb[1:3, , drop = FALSE] * rep(rgb[4, ], each = 3) +
    rep(1 - rgb[4, ], each = 3)
  linear <- ifelse(light <= 0.04045, light / 12.92, ((light + 0.055) / 1.055)^2.4)
  luminance <- as.numeric(c(0.2126, 0.7152, 0.0722) %*% linear)
  ifelse(luminance > 0.21, "#102435", "white")
}

# Grid knows the device and panel size only at drawing time. Fit all labels
# with one scale factor so smaller cells never spill into neighboring cells.
#' @importFrom grid makeContent
#' @export
makeContent.smv_band <- function(x) {
  widths <- grid::convertWidth(x$box$width, "mm", valueOnly = TRUE)
  heights <- grid::convertHeight(x$box$height, "mm", valueOnly = TRUE)
  fit <- vapply(seq_along(x$labels), function(i) {
    text <- grid::textGrob(x$labels[i], rot = x$angle,
                           gp = grid::gpar(fontsize = x$pt, fontface = "bold", lineheight = 0.98))
    w <- grid::convertWidth(grid::grobWidth(text), "mm", valueOnly = TRUE)
    h <- grid::convertHeight(grid::grobHeight(text), "mm", valueOnly = TRUE)
    min(1, 0.91 * widths[i] / max(w, 0.01), 0.83 * heights[i] / max(h, 0.01))
  }, numeric(1))
  names <- grid::textGrob(
    x$labels, x = x$box$x, y = x$box$y, rot = x$angle,
    gp = grid::gpar(col = band_ink(x$box$gp$fill), fontsize = x$pt * min(fit),
                    fontface = "bold", lineheight = 0.98)
  )
  grid::setChildren(x, grid::gList(x$box, names))
}

group_band_geom <- function() ggplot2::ggproto("GeomGroupBand", ggplot2::Geom,
  required_aes = c("x", "y", "label", "fill"),
  default_aes = ggplot2::aes(size = 3.6, angle = 0),
  draw_key = ggplot2::draw_key_blank,
  draw_panel = function(data, panel_params, coord, thickness = 12, cutoff = 0.25) {
    data$xmin <- data$x - 0.444
    data$xmax <- data$x + 0.444
    data$ymin <- -cutoff
    data$ymax <- cutoff
    d <- coord$transform(data, panel_params)
    w <- grid::unit(abs(d$xmax - d$xmin), "native")
    h <- grid::unit(abs(d$ymax - d$ymin), "native")
    if (!is.null(thickness)) {
      fixed <- grid::unit(rep(thickness, nrow(d)), "mm")
      if (inherits(coord, "CoordFlip")) w <- fixed else h <- fixed
    }
    box <- grid::rectGrob(x = d$x, y = d$y, default.units = "native",
                          width = w, height = h, gp = grid::gpar(fill = d$fill, col = NA))
    if (d$size[1] == 0) return(box)
    grid::gTree(box = box, labels = d$label, angle = d$angle[1],
                pt = d$size[1] * 72.27 / 25.4, cl = "smv_band")
  }
)

add_group_band <- function(plot, groups, colors, angle, size, thickness) {
  cutoff <- groups$.smv_band_max[1]
  if (is.null(thickness)) plot <- plot + ggplot2::expand_limits(y = c(-cutoff, cutoff))
  plot +
    ggplot2::layer(
      data = groups,
      mapping = ggplot2::aes(x = .data$.smv_group_position, y = 0,
                             label = .data$.smv_label, fill = .data$.smv_group),
      geom = group_band_geom(), stat = "identity", position = "identity",
      inherit.aes = FALSE, show.legend = FALSE,
      params = list(size = size, angle = angle, thickness = thickness, cutoff = cutoff)
    ) +
    ggplot2::scale_fill_manual(values = colors, guide = "none")
}
