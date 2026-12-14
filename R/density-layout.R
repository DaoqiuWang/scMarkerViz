# Rank points along the measured axis, then step through the group width
# using the golden ratio. Local density controls width, never effect values.
density_offsets <- function(effect, gene, row_id, width) {
  n <- length(effect)
  if (n < 2L || width == 0) return(numeric(n))
  i <- order(effect, gene, row_id, method = "radix")
  if (n < 5L || min(effect) == max(effect)) {
    offsets <- seq(-0.5, 0.5, length.out = n)
  } else {
    # Rescale first so the bandwidth works at very different effect scales.
    z <- effect[i] / max(abs(effect))
    estimate <- stats::density(z, from = min(z), to = max(z))
    d <- stats::approx(estimate$x, estimate$y, xout = z, rule = 2)$y
    phase <- (seq_len(n) * ((sqrt(5) - 1) / 2)) %% 1
    offsets <- (phase - 0.5) * sqrt(d / max(d))
  }
  out <- numeric(n)
  out[i] <- width * offsets
  out
}

position_density <- function(data, spread_by, spread_width) {
  by <- if (spread_by == "direction") {
    interaction(data$.smv_group, data$.smv_direction, drop = TRUE)
  } else {
    data$.smv_group
  }
  x <- as.numeric(data$.smv_group_position)
  for (i in split(seq_len(nrow(data)), by)) {
    x[i] <- x[i] + density_offsets(data$.smv_effect[i], data$.smv_gene[i],
                                  data$.smv_row_id[i], spread_width)
  }
  data$.smv_x <- x
  data
}
