# User text enters the document only as escaped content.
.html_text <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  gsub(">", "&gt;", x, fixed = TRUE)
}

.report_plot <- function(object) {
  tmp <- tempfile(fileext = ".png")
  on.exit(unlink(tmp))
  n <- ceiling(sqrt(nrow(object$centers)))
  grDevices::png(tmp, width = 550 * n, height = 410 * ceiling(nrow(object$centers) / n),
                 res = 115)
  tryCatch(graphics::plot(object), finally = grDevices::dev.off())
  knitr::image_uri(tmp)
}

report_patterns <- function(object, file, title = "Timecourse patterns", overwrite = FALSE) {
  .require_fit(object)
  if (!is.character(file) || length(file) != 1L || is.na(file) || !nzchar(file) ||
      !dir.exists(dirname(file)) || dir.exists(file)) stop("Supply an output file in an existing directory.")
  if (file.exists(file) && !isTRUE(overwrite)) stop("Output already exists. Use overwrite = TRUE to replace it.")
  if (!is.character(title) || length(title) != 1L || is.na(title)) stop("Supply one title.")
  if (!requireNamespace("knitr", quietly = TRUE)) stop("Install knitr for HTML reports.")
  title <- .html_text(title)
  s <- object$settings
  a <- object$assignments
  tab <- function(x) as.character(knitr::kable(x, format = "html", digits = 4, row.names = FALSE,
                                               escape = TRUE))
  groups <- unique(if (is.null(object$statistics)) a$group else object$statistics$group)
  coverage <- do.call(rbind, lapply(groups, function(g) {
    z <- a[a$group == g, ]
    data.frame(arm = g, tested = if (is.null(object$statistics)) NA_integer_ else
                 sum(object$statistics$group == g), profiles = nrow(z),
               assigned = sum(z$status == "assigned"), constant = sum(z$status == "constant"))
  }))
  method <- if (is.null(s$method)) "kmeans" else s$method
  if (is.null(s$engine) && !is.null(object$statistics)) s$engine <- "DESeq2"
  settings <- data.frame(setting = names(s), value = vapply(s, function(val) {
    if (is.null(val)) "none" else paste(val, collapse = ", ")
  }, character(1)))
  html <- c(
    "<!doctype html><html lang='en'><head><meta charset='utf-8'>",
    "<meta name='viewport' content='width=device-width,initial-scale=1'>",
    paste0("<title>", title, "</title>"),
    "<style>body{font:16px/1.5 system-ui,sans-serif;max-width:68rem;margin:auto;padding:2rem}",
    "h1,h2{line-height:1.2}h2{margin-top:2em}img{width:100%}table{border-collapse:collapse;",
    "display:block;overflow:auto;font-variant-numeric:tabular-nums}th,td{padding:.45rem .7rem;",
    "border-bottom:1px solid silver}small{font-weight:600} @media print{img,table{break-inside:avoid}}",
    "</style></head><body>",
    paste0("<small>timecoursePatterns ", utils::packageVersion("timecoursePatterns"), "</small>"),
    paste0("<h1>", title, "</h1>"),
    sprintf("<p><strong>%d assigned profiles</strong> in %d clusters (%s).</p>",
            sum(a$status == "assigned"), nrow(object$centers), .html_text(method)),
    paste0("<p>Timepoints: ", paste(object$times, collapse = ", "), "</p>"),
    "<h2>Trajectories</h2>",
    paste0("<img alt='Standardized trajectories by cluster' src='", .report_plot(object), "'>"),
    "<p>Lines show fitted centers. Bands show the middle half of observed profiles at each time.",
    "Cluster labels describe shapes. They do not establish an interaction between arm and time.</p>",
    tab(object$clusters), "<h2>Coverage</h2>", tab(coverage),
    if (is.null(object$statistics)) "<p>Transformed measurements were supplied directly.</p>" else
      sprintf("<p>%d features were excluded before count testing. Thresholds are listed below.</p>",
              length(object$filtered_ids)),
    "<h2>Fit diagnostics</h2>", tab(object$diagnostics),
    if (s$resamples > 0) "<p>Stability resamples independent libraries with feature selection fixed.</p>" else
      "<p>No replicate resampling was requested.</p>",
    "<h2>Analysis settings</h2>", tab(settings),
    paste0("<p>Rendered with ", .html_text(R.version.string), ".</p></body></html>"))
  tmp <- tempfile(tmpdir = dirname(file))
  on.exit(unlink(tmp))
  writeLines(enc2utf8(html), tmp, useBytes = TRUE)
  if (!file.rename(tmp, file)) stop("Could not finalize report.")
  invisible(normalizePath(file))
}
