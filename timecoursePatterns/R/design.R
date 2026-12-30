# A group-time cell has one set of column indices. Shared baseline columns
# are resampled once and the same draw is used in every arm.
.design <- function(x, samples, baseline) {
  .check_matrix(x)
  if (!is.data.frame(samples) || !all(c("sample", "time") %in% names(samples))) {
    stop("samples must be a data frame with sample and time columns.")
  }
  ids <- as.character(samples$sample)
  if (is.null(colnames(x)) || anyDuplicated(colnames(x)) || anyDuplicated(ids) ||
      anyNA(ids) || any(!nzchar(ids)) || !setequal(ids, colnames(x))) {
    stop("Sample IDs must be unique and match the matrix columns exactly.")
  }
  if (!is.character(baseline) || length(baseline) != 1L || is.na(baseline) ||
      !nzchar(baseline)) stop("baseline must be a single group name.")
  samples$sample <- ids
  rownames(samples) <- ids
  samples$time <- suppressWarnings(as.numeric(as.character(samples$time)))
  times <- sort(unique(samples$time))
  if (any(!is.finite(samples$time)) || length(times) < 3L) {
    stop("Each arm needs at least three finite numeric timepoints.")
  }
  if (!"group" %in% names(samples)) samples$group <- "all"
  samples$group <- as.character(samples$group)
  if (anyNA(samples$group) || any(!nzchar(samples$group))) stop("Missing arm name.")
  # Stable ordering keeps seeded starts and bootstrap draws tied to the same
  # features and libraries even when the samplesheet is shuffled.
  groups <- sort(unique(samples$group), method = "radix")
  arms <- setdiff(groups, baseline)
  if (!length(arms)) stop("No treatment arm found.")
  shared <- samples$group == baseline
  if (any(shared) && !identical(shared, samples$time == times[1L])) {
    stop("Shared samples must be all and only the earliest timepoint.")
  }
  time_id <- match(samples$time, times)
  group_id <- match(samples$group, groups)
  cell <- interaction(group_id, time_id, drop = TRUE)
  cells <- unname(split(seq_along(ids), cell))
  cells <- lapply(cells, function(i) i[order(ids[i], method = "radix")])
  grid <- lapply(arms, function(arm) {
    take <- shared | samples$group == arm
    idx <- match(seq_along(times), time_id[take])
    if (anyNA(idx)) stop("Arm ", arm, " is missing one or more timepoints.")
    as.integer(cell[take][idx])
  })
  names(grid) <- arms
  list(samples = samples, times = times, grid = grid, cells = cells, cell = cell)
}

.cell_means <- function(x, columns) {
  do.call(cbind, lapply(columns, function(i) rowMeans(x[, i, drop = FALSE])))
}

# Build a long index first, so feature IDs never have to encode an arm.
.stack <- function(means, design, index) {
  out <- matrix(NA_real_, nrow(index), length(design$times),
                dimnames = list(NULL, as.character(design$times)))
  for (arm in names(design$grid)) {
    j <- which(index$group == arm)
    out[j, ] <- means[index$feature_id[j], design$grid[[arm]], drop = FALSE]
  }
  out
}

.check_options <- function(k, resamples, seed, nstart, iter_max, turn_fraction, design,
                           selection, pilot_size, method) {
  if (!is.character(method) || length(method) != 1L ||
      !method %in% c("kmeans", "medoids", "fuzzy", "rare")) {
    stop("Choose kmeans, medoids, fuzzy or rare.")
  }
  if (method != "kmeans" && !is.null(pilot_size)) stop("pilot_size requires kmeans.")
  if (!is.numeric(k) || !length(k) || anyDuplicated(k)) {
    stop("Supply distinct integer values of k.")
  }
  k <- sort(vapply(k, .whole, integer(1), name = "k", minimum = 2L, USE.NAMES = FALSE))
  resamples <- .whole(resamples, "resamples", 0L)
  if (!is.null(pilot_size)) pilot_size <- .whole(pilot_size, "pilot_size", max(k) + 1L)
  if (!is.character(selection) || length(selection) != 1L ||
      !selection %in% c("silhouette", "stability")) {
    stop("Choose 'silhouette' or 'stability' for selection.")
  }
  if (length(k) > 1L && selection == "stability" && resamples < 2L) {
    stop("Comparing k by stability requires at least two resamples.")
  }
  if (resamples > 0L && any(lengths(design$cells) < 2L)) {
    stop("Replicate resampling needs at least two samples in every group and timepoint.")
  }
  if (!is.numeric(turn_fraction) || length(turn_fraction) != 1L ||
      !is.finite(turn_fraction) || turn_fraction <= 0 || turn_fraction >= 1) {
    stop("turn_fraction must be strictly between zero and one.")
  }
  list(k = k, resamples = resamples, seed = .whole(seed, "seed", 0L),
       nstart = .whole(nstart, "nstart"), iter_max = .whole(iter_max, "iter_max"),
       turn_fraction = turn_fraction, selection = selection, pilot_size = pilot_size,
       method = method)
}

.all_features <- function(values, design) {
  data.frame(feature_id = rep(rownames(values), length(design$grid)),
             group = rep(names(design$grid), each = nrow(values)))
}
