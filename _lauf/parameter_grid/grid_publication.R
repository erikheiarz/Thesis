# Publication plots use the existing theme and neutral captions. No inference
# about superiority, scale dependence or parameter importance is prewritten.
tg_publication <- function(out, theme_file) {
  suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(patchwork) })
  manifest <- readRDS(file.path(out, "run_manifest.rds"))
  f <- file.path(out, "parameter_grid_results.csv")
  if (!file.exists(f)) { message("Noch keine fertige Kombination; keine Abbildungen."); return(invisible(NULL)) }
  g <- read.csv(f, stringsAsFactors = FALSE, na.strings = "NA")
  for (column in grep("^field_ids_", names(g), value = TRUE)) {
    g[[column]] <- as.character(g[[column]])
    g[[column]][is.na(g[[column]])] <- ""
  }
  pub <- file.path(out, "publication")
  dir.create(pub, recursive = TRUE, showWarnings = FALSE)
  style <- new.env(parent = globalenv()); sys.source(theme_file, style)
  style$PUB_DIR <- pub
  save_plot <- function(p, n, name, caption, w = 19, h = 15) {
    style$save_pub(p, n, name, caption, w = w, h = h, dir = pub)
  }
  expected <- paste(manifest$field_ids_expected, collapse = ";")
  g$complete_field_set <- g$field_ids_zone_1m == expected &
                          g$n_match_zone_1m == length(manifest$field_ids_expected)
  g$pareto <- FALSE
  for (seed in unique(g$seed)) {
    i <- which(g$seed == seed & g$kind == "grid" & g$complete_field_set &
                 is.finite(g$rmse_zone_1m))
    for (j in i) g$pareto[j] <- !any(g$rmse_zone_1m[i] <= g$rmse_zone_1m[j] &
      g$n_stems[i] >= g$n_stems[j] &
      (g$rmse_zone_1m[i] < g$rmse_zone_1m[j] | g$n_stems[i] > g$n_stems[j]))
  }
  write.csv(g, file.path(pub, "T1_parameter_grid_runs.csv"), row.names = FALSE)
  write.csv(g[g$pareto, ], file.path(pub, "T3_pareto_candidates.csv"), row.names = FALSE)
  # Summarise seeds only if they used the identical field-ID set. Missing or
  # changing field coverage is explicit, never rewarded with a smaller RMSE.
  keys <- c("z_min", "z_max_stem", "ransac_tol", "min_inliers", "kind")
  tag <- do.call(paste, c(g[keys], sep = "|"))
  summary <- bind_rows(lapply(split(g, tag), function(d) {
    same <- length(unique(d$field_ids_zone_1m)) == 1L
    x <- d[1, keys, drop = FALSE]
    x$n_seeds <- nrow(d); x$n_stems_mean <- mean(d$n_stems)
    x$n_stems_min <- min(d$n_stems); x$n_stems_max <- max(d$n_stems)
    x$n_match_min <- min(d$n_match); x$n_match_max <- max(d$n_match)
    x$field_sets <- paste(unique(d$field_ids_zone_1m), collapse = " | ")
    x$same_field_set_across_seeds <- same
    x$rmse_mean <- if (same && all(is.finite(d$rmse_zone_1m))) mean(d$rmse_zone_1m) else NA_real_
    x$rmse_min <- if (same && any(is.finite(d$rmse_zone_1m))) min(d$rmse_zone_1m, na.rm = TRUE) else NA_real_
    x$rmse_max <- if (same && any(is.finite(d$rmse_zone_1m))) max(d$rmse_zone_1m, na.rm = TRUE) else NA_real_
    x$complete_field_set <- all(d$complete_field_set)
    x
  }))
  write.csv(summary, file.path(pub, "T2_parameter_grid_summary.csv"), row.names = FALSE)
  heading <- sprintf("Method %s, %s area", manifest$method, manifest$area)
  status <- sprintf("%d/%d completed runs%s", nrow(g), nrow(manifest$plan),
                    if (manifest$smoke) "; DIAGNOSTIC INPUT ONLY" else "")
  colors <- c("#FFFFCC", "#FFEDA0", "#FED976", "#FEB24C", "#FD8D3C",
              "#FC4E2A", "#E31A1C", "#BD0026", "#800026")
  grid <- summary[summary$kind == "grid", , drop = FALSE]
  heat <- function(d, column, label, bad_high) {
    d$.value <- d[[column]]
    d$.label <- ifelse(is.finite(d$.value), sprintf(if (bad_high) "%.1f" else "%.0f", d$.value), "NA")
    # Labels are dark on yellow and white on red, for both scale directions.
    limits <- range(d$.value, finite = TRUE)
    d$.white <- FALSE
    if (all(is.finite(limits))) {
      scaled <- if (diff(limits) == 0) rep(.5, nrow(d)) else (d$.value - limits[1]) / diff(limits)
      d$.white <- if (bad_high) scaled > .6 else scaled < .4
      d$.white[is.na(d$.white)] <- FALSE
    }
    d$.textcolor <- ifelse(d$.white, "white", "grey10")
    ggplot(d, aes(factor(ransac_tol), factor(z_max_stem), fill = .value)) +
      geom_tile(colour = "white", linewidth = .8) +
      geom_tile(data = d[!d$complete_field_set, , drop = FALSE], fill = NA,
                colour = "grey25", linewidth = .7, linetype = "22", width = .88, height = .88) +
      geom_text(aes(label = .label, colour = .textcolor), size = 3.1) +
      scale_colour_identity() +
      scale_fill_gradientn(colours = if (bad_high) colors else rev(colors), name = label,
                           na.value = "grey85") +
      facet_wrap(~ min_inliers, labeller = labeller(min_inliers = function(x) paste("Minimum points:", x))) +
      labs(x = "Inlier tolerance (m)", y = "Upper height limit (m)") + style$theme_pub(11) +
      theme(legend.position = "right", legend.title = element_text(size = 10))
  }
  for (lo in sort(unique(grid$z_min))) {
    d <- grid[grid$z_min == lo, , drop = FALSE]
    p <- patchwork::wrap_plots(heat(d, "rmse_mean", "RMSE\n(degrees)", TRUE),
                              heat(d, "n_stems_mean", "Detected\naxes", FALSE), ncol = 1)
    save_plot(p, 1, sprintf("parameter_grid_zmin%03d", round(lo * 100)),
      c(sprintf("%s. Parameter sensitivity at a lower height limit of %.2f m.", heading, lo),
        paste(status, "Upper panels: field RMSE in the 0-1 m zone relative to each modelled stem base.",
          "Lower panels: axes with a finite whole-stem fit. Colours mark high error or low yield in red.",
          "Dashed outlines indicate incomplete coverage of the recorded reference field-ID set.",
          "Seed summaries of RMSE require identical field-ID sets across completed seeds.",
          "Individual run values, field IDs and coverage are provided in Tables T1 and T2.",
          "Each figure uses its own colour limits; compare numeric labels between figures.")))
  }
  finite <- g[g$kind == "grid" & is.finite(g$rmse_zone_1m), , drop = FALSE]
  p <- ggplot(finite, aes(n_stems, rmse_zone_1m, colour = factor(z_min),
                          shape = complete_field_set)) +
    geom_point(size = 2.5, alpha = .75) +
    geom_point(data = finite[finite$pareto, , drop = FALSE], shape = 21,
                colour = "black", fill = NA, size = 4, stroke = .8) +
    scale_colour_brewer(palette = "Dark2", name = "Lower limit (m)") +
    labs(x = "Detected axes (finite whole-stem fit)", y = "Field RMSE, 0-1 m (degrees)",
         shape = "Complete field set") + style$theme_pub(11)
  save_plot(p, 2, "accuracy_yield", c(paste(heading, "Accuracy and detection yield."),
    paste(status, "Each point represents one completed parameter and seed combination.",
      "Black circles indicate Pareto candidates among grid combinations with the complete recorded field-ID set,",
      "calculated separately per seed. Counts alone do not identify false detections or establish recall.",
      "No parameter choice is automatically transferred to the main analysis.")), h = 12)
  # Matched contrasts: change one parameter, holding all other grid values
  # and the seed fixed. Accuracy contrasts additionally require identical IDs.
  factors <- c("z_min", "z_max_stem", "ransac_tol", "min_inliers")
  contrasts <- list()
  raw <- g[g$kind == "grid", , drop = FALSE]
  for (factor in factors) {
    values <- sort(unique(raw[[factor]]))
    if (length(values) < 2L) next
    for (hi in values[-1]) {
      lo <- values[1]
      other <- c(setdiff(factors, factor), "seed")
      a <- raw[raw[[factor]] == lo, , drop = FALSE]
      b <- raw[raw[[factor]] == hi, , drop = FALSE]
      pair <- merge(a, b, by = other, suffixes = c("_low", "_high"))
      if (!nrow(pair)) next
      same <- pair$field_ids_zone_1m_low == pair$field_ids_zone_1m_high &
              pair$n_match_low >= 2L & pair$n_match_high >= 2L
      delta_rmse <- pair$rmse_zone_1m_high - pair$rmse_zone_1m_low
      delta_rmse[!same] <- NA_real_
      contrasts[[length(contrasts) + 1L]] <- data.frame(parameter = factor, low = lo, high = hi,
        combo_low = pair$combo_id_low, combo_high = pair$combo_id_high, seed = pair$seed,
        same_field_ids = same, delta_rmse_deg = delta_rmse,
        delta_axes = pair$n_stems_high - pair$n_stems_low,
        delta_axes_pct = ifelse(pair$n_stems_low > 0,
          100 * (pair$n_stems_high - pair$n_stems_low) / pair$n_stems_low, NA_real_))
    }
  }
  effects <- bind_rows(contrasts)
  if (!nrow(effects)) effects <- data.frame(parameter = character(), low = numeric(), high = numeric(),
    combo_low = character(), combo_high = character(), seed = integer(), same_field_ids = logical(),
    delta_rmse_deg = numeric(), delta_axes = numeric(), delta_axes_pct = numeric())
  write.csv(effects, file.path(pub, "T4_matched_parameter_contrasts.csv"), row.names = FALSE)
  effect_summary <- data.frame()
  if (nrow(effects)) {
    effect_summary <- bind_rows(lapply(split(effects, paste(effects$parameter, effects$low, effects$high)), function(d) {
      summarise <- function(v) if (any(is.finite(v))) c(n = sum(is.finite(v)),
        median = median(v, na.rm = TRUE), q25 = quantile(v, .25, na.rm = TRUE, names = FALSE),
        q75 = quantile(v, .75, na.rm = TRUE, names = FALSE)) else c(n = 0, median = NA, q25 = NA, q75 = NA)
      a <- summarise(d$delta_rmse_deg); b <- summarise(d$delta_axes_pct)
      data.frame(parameter = d$parameter[1], low = d$low[1], high = d$high[1],
        n_rmse_contrasts = a[1], delta_rmse_median = a[2], delta_rmse_q25 = a[3], delta_rmse_q75 = a[4],
        n_yield_contrasts = b[1], delta_yield_pct_median = b[2], delta_yield_pct_q25 = b[3], delta_yield_pct_q75 = b[4])
    }))
    long <- bind_rows(data.frame(parameter = effects$parameter, contrast = paste(effects$low, "to", effects$high),
      metric = "Change in RMSE (degrees)", value = effects$delta_rmse_deg),
      data.frame(parameter = effects$parameter, contrast = paste(effects$low, "to", effects$high),
      metric = "Change in detected axes (%)", value = effects$delta_axes_pct))
    long <- long[is.finite(long$value), , drop = FALSE]
    if (nrow(long)) {
      p <- ggplot(long, aes(parameter, value, fill = contrast)) +
        geom_hline(yintercept = 0, colour = "grey50", linetype = 2) +
        geom_boxplot(width = .65, outlier.size = .8) + facet_wrap(~ metric, ncol = 1, scales = "free_y") +
        labs(x = "Varied parameter", y = NULL, fill = "Low to high") + style$theme_pub(10)
      save_plot(p, 3, "matched_parameter_effects", c(paste(heading, "Conditional parameter effects."),
        paste(status, "Paired changes hold all other tested parameters and the seed fixed.",
          "RMSE differences additionally require identical matched field-ID sets.",
          "Effects are conditional on the tested ranges and available combinations;",
          "seeds and grid cells are not independent field observations. No significance test is implied.")), h = 16)
    }
  }
  write.csv(effect_summary, file.path(pub, "T5_parameter_effect_summary.csv"), row.names = FALSE)
  coverage <- g[, c("combo_id", "kind", "seed", "n_stems", "n_zone_1m", "n_match_zone_1m",
                     "field_ids_zone_1m", "complete_field_set")]
  write.csv(coverage, file.path(pub, "T6_field_coverage.csv"), row.names = FALSE)
  writeLines(c(heading, status, paste("Expected field IDs:", expected),
    "Primary outcome: RMSE in the 0-1 m zone relative to the modelled base.",
    "Fit source and fixed settings: run_manifest.rds and METHOD_NOTES.txt.",
    "Main results and existing chapter documents are not changed."), file.path(pub, "PUBLICATION_NOTES.txt"))
  invisible(list(summary = summary, effects = effects, pareto = g[g$pareto, ]))
}
