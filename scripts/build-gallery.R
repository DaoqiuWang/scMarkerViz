#!/usr/bin/env Rscript
# From the source root after rendering the README figures, run
# Rscript scripts/build-gallery.R [path/to/index.html]
# Only the maintainer needs base64enc. The resulting page is self-contained.
args <- commandArgs(trailingOnly = TRUE)
target <- if (length(args)) args[[1L]] else "docs/index.html"
if (!requireNamespace("base64enc", quietly = TRUE)) {
  stop("Install base64enc to build the gallery.", call. = FALSE)
}

readme <- readLines("README.md", encoding = "UTF-8")
template <- readLines("scripts/gallery.html.in", encoding = "UTF-8")

extract_r <- function(id) {
  tag <- sprintf("<!-- example:%s -->", id)
  at <- which(trimws(readme) == tag)
  if (length(at) != 1L) stop("Expected one README marker for ", tag)
  block <- trimws(readme)
  start <- which(seq_along(block) > at & nzchar(block))[1L]
  end <- which(seq_along(block) > start & block == "```")[1L]
  if (is.na(start) || !tolower(block[start]) %in% c("```r", "```{r}") ||
      is.na(end) || end <= start + 1L) {
    stop("Expected a fenced R example after ", tag)
  }
  source <- paste(readme[(start + 1L):(end - 1L)], collapse = "\n")
  parse(text = source)
  source <- gsub("&", "&amp;", source, fixed = TRUE)
  source <- gsub("<", "&lt;", source, fixed = TRUE)
  gsub(">", "&gt;", source, fixed = TRUE)
}

assets <- list(
  version = read.dcf("DESCRIPTION")[1L, "Version"],
  csv = base64enc::base64encode("inst/extdata/pbmc_markers.csv")
)
for (id in c("overview", "horizontal", "bands", "compare")) {
  png <- file.path("man", "figures", paste0(id, ".png"))
  assets[[paste0("img_", id)]] <- base64enc::base64encode(png)
  assets[[paste0("code_", id)]] <- extract_r(id)
}

matches <- gregexpr("@@[a-z_]+@@", template)
tokens <- regmatches(template, matches)
keys <- lapply(tokens, function(x) gsub("@@", "", x, fixed = TRUE))
stopifnot(setequal(unlist(keys), names(assets)))
regmatches(template, matches) <- lapply(keys, function(x) unlist(assets[x], use.names = FALSE))
dir.create(dirname(target), showWarnings = FALSE, recursive = TRUE)
writeLines(enc2utf8(template), target, useBytes = TRUE)
message("Wrote ", normalizePath(target, winslash = "/"))
