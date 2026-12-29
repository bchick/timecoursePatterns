# Read identifiers as literal strings, including leading zeroes and "NA".
read_timecourse <- function(counts, samples) {
  read_tsv <- function(path) {
    utils::read.delim(path, colClasses = "character", check.names = FALSE,
                      quote = "", na.strings = character(), fill = FALSE, row.names = NULL)
  }
  tab <- read_tsv(counts)
  if (!identical(names(tab)[1L], "feature_id")) {
    stop("The first column of the counts file must be feature_id.")
  }
  x <- as.matrix(tab[, -1L, drop = FALSE])
  rownames(x) <- tab[[1L]]
  suppressWarnings(storage.mode(x) <- "double")
  .check_matrix(x)
  ss <- read_tsv(samples)
  if (anyDuplicated(names(ss)) || !all(c("sample", "time") %in% names(ss))) {
    stop("Supply unique sample table column names including sample and time.")
  }
  ss$time <- suppressWarnings(as.numeric(ss$time))
  if (any(!is.finite(ss$time))) stop("Supply finite numeric times.")
  list(counts = x, samples = ss)
}
