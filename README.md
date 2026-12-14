# scMarkerViz <img src="man/figures/mark.svg" align="right" width="76" alt="" />

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25180793.svg)](https://doi.org/10.5281/zenodo.25180793)

[中文说明](README_CN.md) · [Example CSV](inst/extdata/pbmc_markers.csv) · [Offline gallery](docs/index.html) · [What's new](NEWS.md)

Compare signed marker effects across cell groups in a single **ggplot**. Supply a differential expression table with one row per gene and group. No Seurat object is required.

![Simulated marker effects in six cell groups. Orange points are positive hits, teal points are negative hits and gray points fall short of the cutoffs.](man/figures/overview.png)

### First plot

<!-- example:overview -->
```r
library(scMarkerViz)

p <- marker_effect_plot(pbmc_markers) +
  ggplot2::labs(y = "Average log2 fold change")
p
```

The six columns represent cell groups. Read effects vertically. Orange and teal points pass both thresholds, **|effect| ≥ 0.25** and **adjusted P ≤ 0.05**. The other points are gray. Wider parts of each cloud indicate higher density *within that group*. Each tail labels its two largest qualifying effects by magnitude.

**All 1,200 rows are simulated.** The same 200 gene names occur in each group. Familiar symbols were placed in the tails for label examples. Other IDs contain `_SIM`. The numbers have no biological interpretation. Inspect `head(pbmc_markers)`, [download the CSV](inst/extdata/pbmc_markers.csv) or [rebuild the table](data-raw/pbmc_markers.R) with seed 2718.

## Install

R 4.1 or later. To install the repository version from GitHub, run

```r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("DaoqiuWang/scMarkerViz")
```

<details>
<summary>Install a local source archive</summary>

Select `scMarkerViz_0.2.0.tar.gz` in the file chooser. Missing dependencies require internet access.

```r
deps <- c("dplyr", "ggplot2", "ggrepel", "rlang")
needed <- deps[!vapply(deps, requireNamespace, logical(1), quietly = TRUE)]
if (length(needed)) install.packages(needed)
install.packages(file.choose(), repos = NULL, type = "source")
```

</details>

To browse the four examples offline, download [docs/index.html](docs/index.html) using **Download raw file**, then open the saved HTML in a browser. It contains the plots, R code and CSV.

## Label different genes in each group

A named list targets specific gene–group pairs. This matters when one gene occurs in every group. Horizontal plots place the first group at the bottom, so reversing the order puts CD4 T at the top. This gradient encodes effect, regardless of significance.

![Horizontal effects with the requested genes labeled at both ends of each row.](man/figures/horizontal.png)

<!-- example:horizontal -->
```r
library(scMarkerViz)

genes <- list(
  "CD4 T" = c("IL7R", "GNLY"), "CD8 T" = c("CD8A", "MS4A1"),
  NK = c("NKG7", "CCR7"), B = c("MS4A1", "NKG7"),
  Monocyte = c("LYZ", "IL7R"), DC = c("FCER1A", "PRF1")
)
marker_effect_plot(
  pbmc_markers, layout = "horizontal", color_by = "effect",
  group_order = rev(names(genes)), group_background = FALSE,
  label = "custom", label_genes = genes, point_alpha = 0.95
) + ggplot2::labs(y = "Average log2 fold change")
```

## Show only hits and color them by group

Raise the effect cutoff to 0.5 and use a uniform spread. Each group has a matching center strip. The strip is a label area. Its edges do not mark the cutoffs.

![Six colors identify the six cell groups. Only rows passing the stricter filter are shown.](man/figures/bands.png)

<!-- example:bands -->
```r
library(scMarkerViz)

marker_effect_plot(
  pbmc_markers, show = "significant", effect_cutoff = 0.5,
  color_by = "group", group_band = TRUE, band_size_mm = 12,
  label = "none",
  point_layout = "spread", spread_by = "direction", point_size = 2
) + ggplot2::labs(y = "Average log2 fold change")
```

## Keep group names legible across figures

![The same three groups, with two effect scales and 12 mm center strips.](man/figures/compare.png)

**Keep the same thickness.** Set `group_band = TRUE, band_size_mm = 12`. The right panel multiplies both values and limits by ten. The strips remain 12 mm high at export. Compare figures at the same physical scale. In horizontal layouts the setting controls strip width and defaults to 32 mm.

**Wrap long names.** `group_label_wrap = 12` inserts line breaks in the display only. Band text scales to fit. Use the original strings in `group_order`, `group_palette` and `label_genes`. Set `group_label_wrap = NULL` to supply your own line breaks.

**Inspect points near zero.** A center strip can cover them, especially with a large effect range. Leave `group_band = FALSE` to keep all points visible. For the old cutoff-based strip, set `group_band = TRUE, band_size_mm = NULL`.

<details>
<summary>Reproduce the two-panel comparison</summary>

<!-- example:compare -->
```r
library(scMarkerViz)

d <- subset(pbmc_markers, cluster %in% c("CD4 T", "CD8 T", "NK"))
key <- c("CD4 T" = "Memory CD4 T cells", "CD8 T" = "Effector CD8 T cells",
         NK = "Natural killer cells")
d$cluster <- unname(key[d$cluster])
d <- subset(d, abs(avg_log2FC) >= 0.9 & p_val_adj <= 0.05)

panel <- function(k) {
  d$score <- d$avg_log2FC * k
  marker_effect_plot(
    d, effect = "score", effect_limits = c(-5, 5) * k,
    group_band = TRUE, band_size_mm = 12, group_label_wrap = 12,
    color_by = "group", label = "none", point_layout = "spread",
    point_size = 1.8
  ) + ggplot2::labs(title = paste0("Range  +/-", 5 * k), y = "Simulated score")
}
a <- panel(1)
b <- panel(10)
grid::grid.newpage()
print(a, vp = grid::viewport(x = 0.25, width = 0.5))
print(b, vp = grid::viewport(x = 0.75, width = 0.5))
```

</details>

### Split crowded plots into pages

`marker_effect_pages()` returns a list of editable plots with shared effect limits and consistent colors. The default is eight groups per page. Here we use three so the example produces two pages. With `show = "significant"`, fully empty pages are skipped.

```r
library(scMarkerViz)

pages <- marker_effect_pages(
  pbmc_markers, groups_per_page = 3,
  group_band = TRUE, band_size_mm = 12, group_label_wrap = 12,
  show = "significant", effect_cutoff = 0.6, label_n = 1
)
pages[[1]]

grDevices::pdf("marker-pages.pdf", width = 9, height = 6)
for (page in pages) print(page)
grDevices::dev.off()
```

Try the [30-group example](scripts/cluster-labels.R) to see how long names wrap across four PDF pages. It repeats the same synthetic values five times for layout testing.

## Use your own results

The default example uses `gene`, `cluster`, `avg_log2FC` and `p_val_adj`. For example, a `FindAllMarkers()` result with these names can go directly into `marker_effect_plot()`. For other headers, specify each mapping. This runnable example renames the bundled columns.

```r
library(scMarkerViz)

results <- pbmc_markers
names(results) <- c("symbol", "annotation", "logFC", "PValue", "FDR")
marker_effect_plot(
  results, gene = "symbol", group = "annotation", effect = "logFC",
  p_value = "PValue", p_adjust = "FDR", label_n = 1
)
```

| Task | Setting |
|---|---|
| Use raw P values | `significance_by = "p_value"`, with `p_value = "PValue"` if needed |
| Use an effect threshold alone | `significance_by = "none"` |
| Adjust automatic labels | `label_n = 1`, `label_direction = "up"` or `label_by = "significance"` |
| Zoom without filtering data | `effect_limits = c(-3, 3)` |
| Change placement | `point_layout = "density"`, `"spread"` or `"jitter"` |
| Adjust text | `group_label_size = 3` for groups, `size = 3` for genes |

Save the plot `p` from the first example with

```r
ggplot2::ggsave("markers.png", p, width = 10.5, height = 6.2, dpi = 300)
ggplot2::ggsave("markers.pdf", p, width = 10.5, height = 6.2)
```

## Reference

Wang, D. (2026). *scMarkerViz* (v0.2.0) [Software]. Zenodo. [DOI 10.5281/zenodo.25180793](https://doi.org/10.5281/zenodo.25180793).

`?marker_effect_plot` · `?marker_effect_pages` · `?pbmc_markers` · `citation("scMarkerViz")`

[Changes from 0.1.1](NEWS.md) · [License](LICENSE) · [Report an issue](https://github.com/DaoqiuWang/scMarkerViz/issues)

<details>
<summary>Rebuild the gallery from source</summary>

Run the following in the repository root after installing the current package, `ragg` and `base64enc`. The figure script executes the four marked examples in this README. The gallery generator embeds their code, plots and the example CSV.

```sh
Rscript scripts/render-figures.R
Rscript scripts/build-gallery.R
```

</details>
