# scMarkerViz 0.2.0

* Try `marker_effect_plot(pbmc_markers)` after installation. All 1,200 rows
  are simulated. The same table ships as a CSV.
* The default plot uses density-shaped placement, a teal and coral scale,
  two labels per direction, and axis labels that keep the zero region visible.
* Use `group_band = TRUE` for fixed-size center strips, `band_size_mm` for
  thickness and `group_label_wrap` for long names. Each strip fits its
  text to the available space at draw time.
* Use `marker_effect_pages()` to split many groups across plots with common
  effect limits and consistent colors.
* Automatic ranking skips duplicate genes within a direction and ignores
  missing P values when sorting by significance. Infinite P values are rejected.
  Arguments such as `size` and `max.overlaps` now override label defaults.

## Moving from 0.1.1

For a similar arrangement use `point_layout = "spread"`, `group_band = TRUE`,
`band_size_mm = NULL`, `group_label_wrap = NULL`, `group_label_size = 3`,
`label_n = 5` and `point_size = 1`. Set `palette` and `group_palette` explicitly
to reuse previous colors. Defaults for the effect and P-value thresholds
are unchanged.
