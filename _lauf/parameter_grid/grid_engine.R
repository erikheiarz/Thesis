# Separate, explicit grid execution. All fit functions and B detection loops
# are read from the main scripts; ordinary main execution is not changed.
tg_hash <- function(files) unname(tools::md5sum(files))
tg_save <- function(object, file) {
  stopifnot(!file.exists(file))
  tmp <- tempfile("checkpoint_", tmpdir = dirname(file))
  on.exit(unlink(tmp))
  saveRDS(object, tmp)
  if (!file.rename(tmp, file)) stop("Checkpoint konnte nicht gespeichert werden: ", file)
}
tg_csv <- function(object, file) {
  tmp <- tempfile("table_", tmpdir = dirname(file))
  on.exit(unlink(tmp))
  write.csv(object, tmp, row.names = FALSE, na = "NA")
  if (!file.copy(tmp, file, overwrite = TRUE)) stop("CSV konnte nicht gespeichert werden: ", file)
}
tg_assignments <- function(file, names, env) {
  for (x in parse(file, keep.source = FALSE))
    if (is.call(x) && identical(x[[1]], as.name("<-")) && is.symbol(x[[2]]) &&
        as.character(x[[2]]) %in% names) eval(x, env)
}
tg_functions <- function(file, env) {
  for (x in parse(file, keep.source = FALSE))
    if (is.call(x) && identical(x[[1]], as.name("<-")) && length(x) == 3L &&
        is.call(x[[3]]) && identical(x[[3]][[1]], as.name("function"))) eval(x, env)
}
tg_fragment <- function(file, first, last) {
  x <- readLines(file, warn = FALSE, encoding = "UTF-8")
  a <- grep(first, x); b <- grep(last, x)
  stopifnot(length(a) == 1L, length(b) == 1L, a < b)
  parse(text = x[a:(b - 1L)], keep.source = FALSE)
}
tg_prepare <- function(method, area, smoke = FALSE) {
  stopifnot(method %in% c("A", "B"), area %in% c("calibration", "application"))
  suppressPackageStartupMessages({
    library(lidR); library(dplyr); library(sf); library(clue); library(readxl)
    if (method == "A") library(RANSAC)
  })
  e <- new.env(parent = globalenv())
  calibration <- identical(area, "calibration")
  config <- if (calibration) "files/config.R" else "files_production/config_production.R"
  # Input area and normalization must remain those of the existing chain.
  e$RUN_TAG <- ""; e$SQUARE_AOI <- FALSE; e$PATH_OVERRIDE <- NULL
  sys.source(config, envir = e)
  if (method == "B") {
    source <- if (calibration) "files/phase2d_stem_only_ransac.R" else
                               "files_production/phase2d_stem_only_ransac.R"
    tg_assignments(source, c("INPUT_LAS", "Z_MIN_STEM", "Z_MAX_STEM", "RANSAC_N_ITER",
      "RANSAC_TOL", "MIN_INLIERS", "MAX_STEMS", "MAX_TILT_DEG", "MIN_AXIS_LEN",
      "MAX_INLIER_Z_GAP", "REMOVAL_RADIUS_FACTOR", "REMOVAL_RADIUS_MIN",
      "MIN_STEM_DIST_XY", "MAX_CONSEC_SKIPS", "HEIGHT_ZONES", "USE_TILED",
      "TILE_SIZE_M", "TILE_BUFFER_M"), e)
    tg_functions(source, e)
    input <- e$INPUT_LAS
    loop <- tg_fragment(source,
      if (calibration) "^pts_remaining <- as.matrix" else "^pts_unsorted <- as.matrix",
      "^# Lon/Lat ergaenzen")
    parent_out <- if (calibration) file.path(e$PATH$out_a2, "stem_only") else e$PATH$out_stem_only
  } else {
    source <- if (calibration) "files/tree_tilt_RANSAC_Cylinder_val.R" else "files_production/phase3_tilt.R"
    tg_functions(source, e)
    if (calibration) {
      tg_assignments(source, c("HEIGHT_ZONES", "PARAMS", "LOW_QUALITY_THRESHOLD",
        "FAIL_THRESHOLD", "TREEID_COL", "COORD_MODE", "PCA_MAX_PERP_DIST", "PCA_MIN_PTS"), e)
      # These are the fixed settings of the current aligned A calibration grid.
      e$PCA_MAX_PERP_DIST <- 1.0; e$PCA_MIN_PTS <- 10L
      input <- file.path(e$PATH$seg_dir, "segmentierte_punktwolke_li2012_nlas_GNSS.laz")
      parent_out <- file.path(e$PATH$out_a2, "field_validation")
    } else {
      input <- e$PATH$seg_las
      parent_out <- file.path(dirname(e$PATH$tilt_csv), "gridoptimum")
    }
    e$USE_PARALLEL <- FALSE
    e$ransac_reg <- RANSAC::ransac_reg
  }
  e$MASTER_SEED <- 42L
  if (!file.exists(input)) stop("Eingang fehlt: ", input)
  las <- lidR::readLAS(input)
  if (lidR::is.empty(las)) stop("Leere Eingangswolke: ", input)
  field <- readxl::read_excel(e$PATH$field_xlsx, sheet = e$FIELD_SHEET,
    skip = e$FIELD_EXCEL_SKIP, col_names = FALSE) |>
    dplyr::select(field_id = 1, h_cm = 2, v_cm = 3, azimuth_field = 4) |>
    dplyr::mutate(dplyr::across(dplyr::everything(), ~ suppressWarnings(as.numeric(.)))) |>
    dplyr::filter(!is.na(field_id), !is.na(h_cm), !is.na(v_cm)) |>
    dplyr::mutate(field_id = as.integer(field_id), tilt_field = atan(h_cm / v_cm) * 180 / pi) |>
    dplyr::filter(is.finite(tilt_field))
  g <- read.csv(e$PATH$gnss_csv)
  # Preserve the original trailing-comma CSV interpretation.
  gnss <- data.frame(field_id = seq_len(nrow(g)),
    E = suppressWarnings(as.numeric(g$Name)), N = suppressWarnings(as.numeric(g$Easting)))
  if (any(!is.finite(gnss$E) | !is.finite(gnss$N))) stop("Ungueltige GNSS-Koordinaten")
  mapping <- NULL
  inputs <- c(input, e$PATH$field_xlsx, e$PATH$gnss_csv, config, source)
  if (method == "A") {
    if (calibration) las <- lidR::filter_poi(las, Classification != 2L)
    if (is.na(sf::st_crs(las))) sf::st_crs(las) <- sf::st_crs(if (calibration) 32608L else e$PROJECT_EPSG)
    las <- e$filter_tree_outliers_pca(las)
    if (calibration) {
      map_file <- file.path(e$PATH$out_a2, "field_validation/matched_li2012_vs_field.csv")
      mapping <- read.csv(map_file)
      mapping <- mapping[is.finite(mapping$tilt_field), c("field_id", "treeID", "tilt_field")]
      stopifnot(!anyDuplicated(mapping$field_id), !anyDuplicated(mapping$treeID))
      inputs <- c(inputs, map_file)
    }
  }
  if (smoke) {
    if (method == "A") {
      ids <- sort(unique(las$treeID[is.finite(las$treeID) & las$treeID > 0]))
      ids <- head(ids, 3L)
      las <- lidR::filter_poi(las, treeID %in% ids)
    } else if (!calibration) {
      x <- gnss$E[1]; y <- gnss$N[1]
      las <- lidR::filter_poi(las, X >= x - 5 & X < x + 5 & Y >= y - 5 & Y < y + 5)
    }
  }
  list(method = method, area = area, e = e, las = las, source = source,
       loop = if (method == "B") loop else NULL, field = as.data.frame(field),
       gnss = gnss, mapping = mapping, input_files = inputs, parent_out = parent_out,
       smoke = smoke, n_input = lidR::npoints(las),
       fit_path = if (method == "B") if (calibration) "main sequential D loop" else
         "main tiled D1 loop" else if (calibration) "aligned grid sequential fit_one_tree + PCA" else
         "main fit_all_trees + PCA + harmonised gap check")
}
tg_fit <- function(ctx, setting) {
  e <- ctx$e
  e$MASTER_SEED <- as.integer(setting$seed)
  set.seed(e$MASTER_SEED)
  if (ctx$method == "B") {
    e$Z_MIN_STEM <- setting$z_min; e$Z_MAX_STEM <- setting$z_max_stem
    e$RANSAC_TOL <- setting$ransac_tol; e$MIN_INLIERS <- as.integer(setting$min_inliers)
    zlo <- setting$z_min; zhi <- setting$z_max_stem
    e$las_stems <- lidR::filter_poi(ctx$las, Classification != 2L & Z >= zlo & Z <= zhi)
    if (lidR::npoints(e$las_stems) < e$MIN_INLIERS) return(data.frame())
    # Exact expressions from the real main D/E sections, including per-tile
    # seeds, ordering, gap checks, acceptance and cross-tile deduplication.
    eval(ctx$loop, e)
    return(as.data.frame(e$res))
  }
  zlo <- setting$z_min; zhi <- setting$z_max_stem
  subset <- if (is.na(zlo)) lidR::filter_poi(ctx$las, Z <= zhi) else
    lidR::filter_poi(ctx$las, Z >= zlo & Z <= zhi)
  if (lidR::is.empty(subset)) return(data.frame())
  e$PARAMS$ransac_tol <- setting$ransac_tol
  e$PARAMS$min_pts <- as.integer(setting$min_inliers)
  e$HEIGHT_ZONES <- list(zone_1m = 1.0, zone_2m = 2.0, zone_5m = 5.0, zone_total = NA_real_)
  old <- options(seg.harmonised = identical(ctx$area, "application"), seg.max_z_gap = 0.5)
  on.exit(options(old), add = TRUE)
  if (ctx$area == "application") {
    res <- e$fit_all_trees(subset)
    return(as.data.frame(e$add_coordinates(res, sf::st_crs(subset))))
  }
  d <- as.data.frame(subset@data[, c("X", "Y", "Z", "treeID")])
  d <- d[!is.na(d$treeID) & d$treeID > 0, ]
  ids <- sort(unique(d$treeID))
  res <- dplyr::bind_rows(lapply(ids, function(tid) {
    tp <- d[d$treeID == tid, c("X", "Y", "Z")]
    if (nrow(tp) < 3L) return(e$make_na_result(nrow(tp), e$HEIGHT_ZONES, "too_few_pts"))
    e$fit_one_tree(tp, e$HEIGHT_ZONES, e$PARAMS)
  }))
  res$treeID <- ids
  res$easting <- res$x0; res$northing <- res$y0
  as.data.frame(res)
}
tg_match <- function(ctx, res, max_distance = 2.0) {
  zones <- paste0("tilt_", c("zone_1m", "zone_2m", "zone_5m", "zone_total"))
  empty <- data.frame(field_id = integer(), treeID = integer(), dist_m = numeric(), tilt_field = numeric())
  for (z in zones) empty[[z]] <- numeric()
  if (!nrow(res)) return(empty)
  if (!is.null(ctx$mapping)) {
    m <- ctx$mapping
    i <- match(m$treeID, res$treeID)
    for (z in zones) m[[z]] <- res[[z]][i]
    g <- ctx$gnss[match(m$field_id, ctx$gnss$field_id), ]
    m$dist_m <- sqrt((res$easting[i] - g$E)^2 + (res$northing[i] - g$N)^2)
    return(m)
  }
  ok <- is.finite(res$easting) & is.finite(res$northing)
  if (ctx$method == "A") ok <- ok & is.finite(res$tilt_zone_total) else
    ok <- ok & (is.finite(res$tilt_zone_1m) | is.finite(res$tilt_zone_total))
  res <- res[ok, , drop = FALSE]
  if (nrow(res) < 2L) return(empty)
  gn <- ctx$gnss
  D <- sqrt(outer(gn$E, res$easting, "-")^2 + outer(gn$N, res$northing, "-")^2)
  nr <- nrow(D); nc <- ncol(D); big <- max_distance * 100
  cost <- D; cost[cost > max_distance] <- big
  if (nr > nc) cost <- cbind(cost, matrix(big, nr, nr - nc))
  if (nc > nr) cost <- rbind(cost, matrix(big, nc - nr, nc))
  a <- as.integer(clue::solve_LSAP(cost, maximum = FALSE))[seq_len(nr)]
  distance <- ifelse(a <= nc, D[cbind(seq_len(nr), pmin(a, nc))], Inf)
  k <- which(distance <= max_distance)
  if (!length(k)) return(empty)
  m <- data.frame(field_id = gn$field_id[k], treeID = res$treeID[a[k]], dist_m = round(distance[k], 3))
  m$tilt_field <- ctx$field$tilt_field[match(m$field_id, ctx$field$field_id)]
  for (z in zones) m[[z]] <- res[[z]][a[k]]
  m
}
tg_metrics <- function(res, pairs) {
  out <- data.frame(n_stems = if (nrow(res)) sum(is.finite(res$tilt_zone_total)) else 0L,
                    n_zone_1m = if (nrow(res)) sum(is.finite(res$tilt_zone_1m)) else 0L)
  for (z in c("zone_1m", "zone_2m", "zone_5m", "zone_total")) {
    ok <- is.finite(pairs$tilt_field) & is.finite(pairs[[paste0("tilt_", z)]])
    d <- pairs[[paste0("tilt_", z)]][ok] - pairs$tilt_field[ok]
    out[[paste0("n_match_", z)]] <- length(d)
    out[[paste0("field_ids_", z)]] <- paste(sort(pairs$field_id[ok]), collapse = ";")
    out[[paste0("rmse_", z)]] <- if (length(d) >= 2L) sqrt(mean(d^2)) else NA_real_
    out[[paste0("bias_", z)]] <- if (length(d) >= 2L) mean(d) else NA_real_
    out[[paste0("mae_", z)]] <- if (length(d) >= 2L) mean(abs(d)) else NA_real_
  }
  out$n_match <- out$n_match_zone_1m
  out
}
tg_plan <- function(config, method, smoke = FALSE) {
  if (smoke) {
    g <- data.frame(z_min = 0.2, z_max_stem = 5.0, ransac_tol = if (method == "A") .05 else .10,
                    min_inliers = if (method == "A") 50L else 80L, seed = 42L)
  } else g <- expand.grid(z_min = config$z_min, z_max_stem = config$z_max,
    ransac_tol = config$tolerance, min_inliers = config$min_points, seed = config$seeds,
    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  if (!nrow(g) || any(!is.finite(as.matrix(g))) || any(g$z_min < 0) ||
      any(g$z_min >= g$z_max_stem) || any(g$ransac_tol <= 0) || any(g$min_inliers < 3) ||
      any(g$min_inliers != as.integer(g$min_inliers)) || any(g$seed < 0) ||
      any(g$seed > .Machine$integer.max - 1000000) ||
      any(g$seed != as.integer(g$seed))) stop("Ungueltige Gittereinstellungen")
  if (length(config$max_match_distance) != 1L || !is.finite(config$max_match_distance) ||
      config$max_match_distance <= 0) stop("Ungueltige Matching-Distanz")
  g$kind <- "grid"
  if (method == "A" && isTRUE(config$include_A_reference)) {
    reference <- data.frame(z_min = NA_real_, z_max_stem = 5.0, ransac_tol = .05,
      min_inliers = 50L, seed = if (smoke) 42L else config$seeds, kind = "reference_no_lower_cut")
    g <- rbind(g, reference)
  }
  g$combo_id <- sprintf("c%04d", seq_len(nrow(g)))
  g
}
tg_collect <- function(out) {
  files <- list.files(file.path(out, "checkpoints"), "[.]rds$", full.names = TRUE)
  records <- lapply(files, readRDS)
  if (!length(records)) return(data.frame())
  dplyr::bind_rows(lapply(records, function(x) cbind(x$setting, x$metrics,
    elapsed_seconds = x$elapsed_seconds)))
}
tg_run <- function(ctx, config, out, resume = FALSE, max_new = Inf, engine_files = character()) {
  plan <- tg_plan(config, ctx$method, ctx$smoke)
  files <- unique(c(ctx$input_files, engine_files))
  if (any(!file.exists(files))) stop("Quelldatei fuer Manifest fehlt")
  signature <- list(schema = "tilt_parameter_grid_v1", method = ctx$method, area = ctx$area,
    config = config, plan = plan, files = setNames(tg_hash(files), files),
    fit_path = ctx$fit_path, smoke = ctx$smoke, n_input = ctx$n_input,
    field_ids_expected = sort(if (!is.null(ctx$mapping)) ctx$mapping$field_id else ctx$field$field_id),
    fixed_parameters = if (ctx$method == "A") ctx$e$PARAMS[setdiff(names(ctx$e$PARAMS),
      c("ransac_tol", "min_pts"))] else mget(c("RANSAC_N_ITER",
      "MAX_STEMS", "MAX_TILT_DEG", "MIN_AXIS_LEN", "MAX_INLIER_Z_GAP",
      "REMOVAL_RADIUS_FACTOR", "REMOVAL_RADIUS_MIN", "MIN_STEM_DIST_XY", "MAX_CONSEC_SKIPS"), ctx$e),
    r_version = R.version.string, package_versions = vapply(c("lidR", "RANSAC", "sf", "clue"),
      function(p) as.character(utils::packageVersion(p)), character(1)))
  manifest <- file.path(out, "run_manifest.rds")
  if (file.exists(manifest)) {
    if (!resume) stop("Laufordner existiert. Mit --grid-resume fortsetzen oder neuen Namen verwenden.")
    if (!identical(readRDS(manifest), signature)) stop("Fortsetzung abgelehnt: Eingaben, Code oder Einstellungen geaendert.")
  } else {
    if (dir.exists(out) && length(list.files(out, all.files = TRUE, no.. = TRUE))) stop("Laufordner ist nicht leer")
    dir.create(file.path(out, "checkpoints"), recursive = TRUE, showWarnings = FALSE)
    dir.create(file.path(out, "combinations"), recursive = TRUE, showWarnings = FALSE)
    tg_save(signature, manifest)
    tg_csv(plan, file.path(out, "parameter_grid_plan.csv"))
    writeLines(c(sprintf("Method %s, %s", ctx$method, ctx$area), ctx$fit_path,
      if (ctx$smoke) "DIAGNOSTIC ONLY: reduced input, no thesis results" else "Full original input area",
      "Primary evaluation: zone_1m; own matched field sets stored explicitly.",
      "A calibration uses the existing manual crown mapping; other paths use original Hungarian matching.",
      "A calibration preserves its original fit implementation; A application preserves harmonised gap checking.",
      "All height zones are relative to the modelled stem base; z_min can move that base.",
      "Counts are detection yield, not validated recall or precision.",
      "No automatic replacement of selected parameters or chapter files."), file.path(out, "METHOD_NOTES.txt"))
  }
  n_new <- 0L
  for (i in seq_len(nrow(plan))) {
    cell <- plan[i, , drop = FALSE]
    checkpoint <- file.path(out, "checkpoints", paste0(cell$combo_id, ".rds"))
    if (file.exists(checkpoint)) {
      old <- readRDS(checkpoint)
      if (!identical(old$setting, cell)) stop("Checkpoint gehoert zu anderer Kombination")
      cat(sprintf("[%d/%d] %s bereits fertig\n", i, nrow(plan), cell$combo_id))
      next
    }
    if (n_new >= max_new) break
    dir <- file.path(out, "combinations", cell$combo_id)
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    cat(sprintf("[%d/%d] %s: zmin=%s zmax=%g tol=%g min=%d seed=%d\n", i, nrow(plan),
      cell$combo_id, cell$z_min, cell$z_max_stem, cell$ransac_tol, cell$min_inliers, cell$seed))
    t0 <- Sys.time()
    log <- file(file.path(dir, "fit.log"), open = "wt")
    depth <- sink.number(); sink(log)
    record <- tryCatch({
      res <- tg_fit(ctx, cell)
      pairs <- tg_match(ctx, res, config$max_match_distance)
      list(setting = cell, metrics = tg_metrics(res, pairs),
           results = res, field_pairs = pairs,
           elapsed_seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")))
    }, error = function(error) error, finally = {
      while (sink.number() > depth) sink()
      close(log)
    })
    if (inherits(record, "error")) stop("Kombination ", cell$combo_id, " fehlgeschlagen: ", conditionMessage(record))
    tg_csv(record$results, file.path(dir, "axis_results.csv"))
    tg_csv(record$field_pairs, file.path(dir, "field_pairs.csv"))
    tg_save(record, checkpoint)
    n_new <- n_new + 1L
    table <- tg_collect(out)
    tg_csv(table, file.path(out, "parameter_grid_results.csv"))
    cat(sprintf("  fertig: %d Achsen; n=%d; RMSE 0-1m=%s\n", record$metrics$n_stems,
      record$metrics$n_match, format(round(record$metrics$rmse_zone_1m, 3))))
  }
  table <- tg_collect(out)
  if (nrow(table)) tg_csv(table, file.path(out, "parameter_grid_results.csv"))
  invisible(list(table = table, planned = nrow(plan), completed = nrow(table), out = out))
}
tg_cli <- function(method, area) {
  args <- commandArgs(trailingOnly = TRUE)
  value <- function(key, default = NULL) {
    x <- args[startsWith(args, paste0(key, "="))]
    if (length(x) > 1L) stop("Doppeltes Argument: ", key)
    if (length(x)) substring(x, nchar(key) + 2L) else default
  }
  known <- c("--parameter-grid", "--grid-run", "--grid-profile", "--grid-resume",
             "--grid-max-new", "--grid-render-only")
  if (any(!sub("=.*", "", args) %in% known)) stop("Unbekanntes Gitterargument")
  profile <- value("--grid-profile", "full")
  if (!profile %in% c("full", "smoke")) stop("Profil muss full oder smoke sein")
  label <- value("--grid-run", paste0("grid_", profile, "_", format(Sys.time(), "%Y%m%d_%H%M%S")))
  if (!grepl("^[A-Za-z0-9][A-Za-z0-9_-]{0,63}$", label)) stop("Ungueltiger Laufname")
  max_new <- as.numeric(value("--grid-max-new", "Inf"))
  if (is.na(max_new) || max_new < 0 || (is.finite(max_new) && max_new != floor(max_new))) stop("Ungueltige Laufbegrenzung")
  module <- "../_lauf/parameter_grid"
  cenv <- new.env(); sys.source(file.path(module, "grid_config.R"), cenv)
  config <- cenv$TILT_GRID_CONFIG
  if (!identical(config$primary_zone, "zone_1m")) stop("Primaere Bewertungszone muss zone_1m sein")
  render_only <- "--grid-render-only" %in% args
  if (!render_only) {
    ctx <- tg_prepare(method, area, smoke = profile == "smoke")
    parent <- ctx$parent_out
  } else {
    parent <- if (area == "calibration") file.path("outputs/A2_detektion_parametertest_6.2",
      if (method == "A") "field_validation" else "stem_only") else
      file.path("outputs_production/B03_detektion", if (method == "A") "tree_tilt/gridoptimum" else "stem_only")
  }
  out <- file.path(parent, "parameter_grid", label)
  engine_files <- file.path(module, c("grid_config.R", "grid_engine.R", "grid_publication.R"))
  if (!render_only) {
    result <- tg_run(ctx, config, out, resume = "--grid-resume" %in% args,
                     max_new = max_new, engine_files = engine_files)
    cat(sprintf("Gitterstand: %d von %d Kombinationen fertig.\n", result$completed, result$planned))
  } else if (!file.exists(file.path(out, "run_manifest.rds"))) stop("Laufmanifest fehlt")
  penv <- new.env(parent = globalenv())
  sys.source(file.path(module, "grid_publication.R"), penv)
  penv$tg_publication(out, if (area == "calibration") "files/pub_theme.R" else
                       "files_production/rq3_microrelief/pub_theme.R")
  cat("Ergebnisordner: ", normalizePath(out, winslash = "/"), "\n", sep = "")
  invisible(out)
}
