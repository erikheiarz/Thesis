# Studienauswahl 27.10.2026: nur Datenpfade, keine Aenderung der Fits.
source("files_production/study_20261027/plan.R")
if (study_enabled()) {
  if (!exists("PATH_OVERRIDE")) PATH_OVERRIDE <- list()
  PATH_OVERRIDE$out_stem_only <- study_active_b_dir()
  PATH_OVERRIDE$seg_las <- study_active_a_seg()
}
# A verified CLI-only prefix does not change the recorded B03 fitting body.
# All other input and script checks remain strict. The equivalence record is
# generated only after byte-for-byte comparison of the complete old body.
b03_source_checksum_matches <- function(path, expected) {
  if (!file.exists(path)) return(FALSE)
  actual <- unname(tools::md5sum(path))
  if (identical(actual, expected)) return(TRUE)
  if (!identical(path, "files_production/phase3_tilt_gridoptimum.R")) return(FALSE)
  f <- "../_lauf/parameter_grid/source_equivalence.csv"
  if (!file.exists(f)) return(FALSE)
  a <- tryCatch(read.csv(f, stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(a) || !all(c("source", "before_md5", "after_md5", "body_identical") %in% names(a)))
    return(FALSE)
  ok <- any(a$source == path & a$before_md5 == expected & a$after_md5 == actual &
              a$body_identical == "TRUE")
  if (isTRUE(ok)) message("B03-Pruefung: identischer Rechenteil; attestierter Gitter-CLI-Vorspann.")
  isTRUE(ok)
}

# Read the settings actually recorded with the B03 fits; no fitting occurs.
load_gridoptimum_run <- function(result_csv) {
  results <- read.csv(result_csv)
  folder <- file.path(dirname(result_csv), "checkpoints")
  files <- list.files(folder, pattern = "[.]rds$", full.names = TRUE)
  if (!length(files)) stop("B03 fit checkpoint missing; run parameters must not be guessed")
  files <- files[order(file.info(files)$mtime, decreasing = TRUE)]
  same_numeric <- function(a, b) {
    if (length(a) != length(b) || !identical(is.na(a), is.na(b))) return(FALSE)
    ok <- is.finite(a) & is.finite(b)
    all(is.na(a) | ok) && all(abs(a[ok] - b[ok]) <= 1e-8)
  }
  for (file in files) {
    run <- tryCatch(readRDS(file), error = function(e) NULL)
    if (is.null(run) || !identical(run$schema, "phase3_raw_fits_v1") ||
        !isTRUE(run$harmonised) || !isTRUE(is.infinite(run$max_trees))) next
    raw <- run$results
    fields <- c("treeID", "n_stem", "z_base", "z_top", "tilt_zone_1m", "tilt_zone_5m", "tilt_zone_total")
    if (!is.data.frame(raw) || nrow(raw) != nrow(results) ||
        !all(fields %in% names(raw)) || !all(fields %in% names(results)) ||
        anyDuplicated(raw$treeID) || anyDuplicated(results$treeID)) next
    index <- match(results$treeID, raw$treeID)
    if (anyNA(index) || !all(vapply(fields, function(k)
        same_numeric(results[[k]], raw[[k]][index]), logical(1)))) next
    sources <- names(run$source_md5)
    if (!length(sources) || any(!file.exists(sources)) ||
        !all(vapply(seq_along(sources), function(i)
          b03_source_checksum_matches(sources[i], unname(run$source_md5[i])), logical(1))))
      stop("B03 checkpoint matches the CSV but its recorded input/script checksums changed")
    if (!is.finite(run$z_max) || run$z_max <= 0 || !is.list(run$parameters))
      stop("Invalid B03 checkpoint parameters")
    pca_distance <- if(!is.null(run$variant$pca_max_distance)) run$variant$pca_max_distance else 1
    assign("PCA_MAX_PERP_DIST",pca_distance,envir=globalenv())
    message(sprintf("B03-Laufparameter aus passendem Checkpoint: tol %.2f m, Abschnitt %.1f m, min_pts %d",
                    run$parameters$ransac_tol, run$z_max, run$parameters$min_pts))
    return(list(parameters = run$parameters, z_max = run$z_max,
                checkpoint = file, results = results, pca_distance = pca_distance))
  }
  stop("No full harmonised B03 checkpoint matches the current result CSV")
}

# Reconstruct and check all selected point sets before any random refits.
# Return the original rebuild function's values, preserving its point order.
validate_stem_sets <- function(d, index, rows, params, rebuild) {
  output <- vector("list", nrow(rows))
  for (i in seq_len(nrow(rows))) {
    tid <- as.character(rows$treeID[i])
    ii <- index[[tid]]
    if (!length(ii)) stop("No source points for treeID ", tid)
    tp <- as.data.frame(d[ii, c("X", "Y", "Z", "Classification")])
    rebuilt <- rebuild(tp, params)
    p <- if (is.data.frame(rebuilt)) rebuilt else rebuilt$pts
    if (!is.data.frame(p) || nrow(p) != rows$n_stem[i])
      stop(sprintf("Stem-point reconstruction differs for treeID %s: %d vs CSV %d",
                   tid, if (is.data.frame(p)) nrow(p) else 0L, rows$n_stem[i]))
    z_base <- if (!is.data.frame(rebuilt) && !is.null(rebuilt$z_base)) rebuilt$z_base
              else as.numeric(quantile(tp$Z, params$z_base_prob, na.rm = TRUE))
    if (!is.finite(z_base) || abs(z_base - rows$z_base[i]) > 1e-8)
      stop("Stem-base reconstruction differs for treeID ", tid)
    for (zone in intersect(c("zone_1m", "zone_5m", "zone_total"),
                           sub("^n_pts_", "", names(rows)))) {
      upper <- switch(zone, zone_1m = 1, zone_5m = 5, zone_total = Inf)
      n_zone <- sum(p$Z <= z_base + upper)
      expected <- rows[[paste0("n_pts_", zone)]][i]
      if (is.finite(expected) && n_zone != expected)
        stop("Zone point count differs for treeID ", tid, " / ", zone)
    }
    output[[i]] <- rebuilt
  }
  message(sprintf("Stammpunkte vor Zufalls-Fits validiert: %d von %d", length(output), nrow(rows)))
  output
}
