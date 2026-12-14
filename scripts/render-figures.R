# From the repository root after installing this version of scMarkerViz.
# Run the very same snippets readers see, without evaluating install commands.
stopifnot(requireNamespace("ragg", quietly = TRUE))
readme <- readLines("README.md", encoding = "UTF-8")
dir.create("man/figures", recursive = TRUE, showWarnings = FALSE)
heights <- c(overview = 6.2, horizontal = 6.6, bands = 5.8, compare = 5.4)
for (id in names(heights)) {
  start <- which(readme == sprintf("<!-- example:%s -->", id))
  stopifnot(length(start) == 1L, readme[start + 1L] == "```r")
  end <- min(which(readme == "```" & seq_along(readme) > start + 1L))
  code <- readme[seq.int(start + 2L, end - 1L)]
  path <- file.path("man", "figures", paste0(id, ".png"))
  ragg::agg_png(path, width = 10.5, height = heights[[id]], units = "in",
                res = 192, background = "white")
  tryCatch({
    chart <- eval(parse(text = code), envir = new.env(parent = globalenv()))
    if (id != "compare") {
      stopifnot(inherits(chart, "ggplot"))
      print(chart)
    }
  }, finally = grDevices::dev.off())
}
