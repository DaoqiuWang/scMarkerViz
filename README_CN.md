# scMarkerViz <img src="man/figures/mark.svg" align="right" width="76" alt="" />

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25180793.svg)](https://doi.org/10.5281/zenodo.25180793)

[English](README.md) · [示例 CSV](inst/extdata/pbmc_markers.csv) · [离线图集](docs/index.html) · [版本变化](NEWS.md)

用一张图比较多个细胞群的标记基因效应。输入是普通差异表达表，每行对应一个基因在一个细胞群中的结果。函数返回可继续编辑的 **ggplot** 对象，无需加载 Seurat。

![六个模拟细胞群的标记基因效应分布，橙红色表示显著上调，青色表示显著下调，灰色表示未同时满足筛选条件。](man/figures/overview.png)

### 第一张图

<!-- example:overview -->
```r
library(scMarkerViz)

p <- marker_effect_plot(pbmc_markers) +
  ggplot2::labs(y = "Average log2 fold change")
p
```

每一列对应一个细胞群，点的高度是效应值。橙红色和青色的点同时满足 **|效应值| ≥ 0.25** 和 **调整后 P ≤ 0.05**，其余点为灰色。组内点云越宽，说明该效应值附近的记录越密集。默认分别标出每组上调和下调幅度最大的两个过阈值基因。

**示例的 1,200 行数据均为模拟数据。** 每组都有相同的 200 个基因名。为了演示标注，部分常见基因名被放在分布两端，其余模拟编号含有 `_SIM`。这些数值不能用于生物学推断。可以用 `head(pbmc_markers)` 查看数据，直接[下载 CSV](inst/extdata/pbmc_markers.csv)，或运行[生成脚本](data-raw/pbmc_markers.R)复现数据。随机种子为 2718。

## 安装

需要 R 4.1 或更高版本。安装 GitHub 仓库中的版本可运行以下代码。

```r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("DaoqiuWang/scMarkerViz")
```

<details>
<summary>从本地源码包安装</summary>

在弹出的选择框中打开 `scMarkerViz_0.2.0.tar.gz`。如缺少依赖包，需要联网安装。

```r
deps <- c("dplyr", "ggplot2", "ggrepel", "rlang")
needed <- deps[!vapply(deps, requireNamespace, logical(1), quietly = TRUE)]
if (length(needed)) install.packages(needed)
install.packages(file.choose(), repos = NULL, type = "source")
```

</details>

想离线查看四张图和对应代码，可以在 [docs/index.html](docs/index.html) 页面选择 **Download raw file**，保存后用浏览器打开。图、代码和 CSV 都包含在这一个文件中。

## 按细胞群指定要标注的基因

同一个基因可能出现在每个细胞群里。用带组名的列表，可以分别指定每组要标注的基因。横向布局的第一组在最下方，示例用 `rev()` 把 CD4 T 放在最上方。这张图的颜色连续表示效应值。

![横向布局按组标注两端指定的基因，颜色从负效应的青色过渡到正效应的橙红色。](man/figures/horizontal.png)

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

## 只看过阈值的基因

将效应阈值提高到 0.5，用均匀铺开的点比较各组结果。点和中央色带按组配色。色带用于放置组名，边缘不代表阈值。

![六个细胞群的筛选结果，点与所属组的中央色带同色。](man/figures/bands.png)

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

## 让多张图的标签区域保持等高

![左右图纵轴范围分别为正负 5 和正负 50，两张图的中央色带都高 12 毫米。](man/figures/compare.png)

**坐标轴范围相差很大时**，在每张图里设置 `group_band = TRUE, band_size_mm = 12`。右图把模拟分数和坐标范围同时放大 10 倍，导出时两图的中央色带仍然都是 12 毫米高。排版时请按相同比例缩放各图。横图中该参数控制色带宽度，默认 32 毫米。

**组名过长时**，`group_label_wrap = 12` 会按显示宽度换行。带内文字会根据可用空间统一缩小。换行只影响显示，`group_order`、`group_palette` 和 `label_genes` 仍使用原始名称。想自己指定换行位置，可以设 `group_label_wrap = NULL`，在原始名称里加入 `\n`。

**需要看清零点附近的数据时**，保留默认的 `group_band = FALSE`。中央色带会遮住近零的点，纵轴范围越大越需要留意。要沿用旧版按效应阈值控制色带厚度的做法，设置 `group_band = TRUE, band_size_mm = NULL`。

<details>
<summary>复现上面的两张对照图</summary>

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

### 细胞群太多时，按组分页

`marker_effect_pages()` 返回一组可以分别编辑的图。各页共用效应轴范围和配色规则。默认每页最多 8 组，这里用每页 3 组把示例分成两页。只显示过阈值基因时，整页都没有命中的页面会被跳过。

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

想看长组名和大量分组放在一起的效果，可以运行 [30 组分页示例](scripts/cluster-labels.R)。脚本将同一套模拟值重复五次来测试排版，生成四页 PDF。

## 换成自己的数据

内置示例使用 `gene`、`cluster`、`avg_log2FC` 和 `p_val_adj`。如果 `FindAllMarkers()` 结果包含这些列，可以直接把结果表传给 `marker_effect_plot()`。下面先给示例表换一套列名，再显式指定映射，整段可以直接运行。

```r
library(scMarkerViz)

results <- pbmc_markers
names(results) <- c("symbol", "annotation", "logFC", "PValue", "FDR")
marker_effect_plot(
  results, gene = "symbol", group = "annotation", effect = "logFC",
  p_value = "PValue", p_adjust = "FDR", label_n = 1
)
```

| 需求 | 参数 |
|---|---|
| 使用原始 P 值 | `significance_by = "p_value"`，必要时指定 `p_value = "PValue"` |
| 只有效应值 | `significance_by = "none"` |
| 每组每个方向只标一个基因 | `label_n = 1` |
| 仅标上调或按显著性排序 | `label_direction = "up"` 或 `label_by = "significance"` |
| 保留数据，仅缩放显示范围 | `effect_limits = c(-3, 3)` |
| 选择点的排列方式 | `point_layout = "density"`、`"spread"` 或 `"jitter"` |
| 调整文字大小 | 组名用 `group_label_size = 3`，基因名用 `size = 3` |

用第一段示例生成的 `p` 导出 PNG 和矢量 PDF。

```r
ggplot2::ggsave("markers.png", p, width = 10.5, height = 6.2, dpi = 300)
ggplot2::ggsave("markers.pdf", p, width = 10.5, height = 6.2)
```

## 帮助与引用

Wang, D. (2026). *scMarkerViz* (v0.2.0) [Software]. Zenodo. [DOI 10.5281/zenodo.25180793](https://doi.org/10.5281/zenodo.25180793).

`?marker_effect_plot` · `?marker_effect_pages` · `?pbmc_markers` · `citation("scMarkerViz")`

[从 0.1.1 升级](NEWS.md) · [许可证](LICENSE) · [问题反馈](https://github.com/DaoqiuWang/scMarkerViz/issues)

<details>
<summary>重新生成发布页配图和离线图集</summary>

安装当前源码版本和开发用的 `ragg`、`base64enc` 后，在仓库根目录运行以下命令。第一个脚本执行英文 README 中标记的四段示例，第二个脚本把示例、图片和 CSV 嵌入图集。

```sh
Rscript scripts/render-figures.R
Rscript scripts/build-gallery.R
```

</details>
