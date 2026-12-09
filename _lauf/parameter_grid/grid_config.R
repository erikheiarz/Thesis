# Used only by the explicit --parameter-grid command-line mode.
# The ordinary main runs and their selected settings remain unchanged.
#
# DEAKTIVIERT am 23.10.2026. Dieses Zusatzgitter lief neben dem Kalibriergitter
# von Schritt A2, auch auf der Anwendungsflaeche und dort an denselben
# Feldbaeumen. Seine Achsen stecken jetzt im Kalibriergitter selbst:
#   Methode B (project_val/files/phase2d_stem_only_ransac.R): Toleranz
#     0,05/0,10/0,15 m x Untergrenze z_min 0,10/0,20/0,30 m x Obergrenze 5/6 m
#     x Mindestinlier 50/80/120 = 54 Kombinationen
#   Methode A (project_val/files/calibration_chapter/grid_presegmented_aligned.R):
#     Toleranz x Obergrenze 5/6 m x Mindestinlier = 18 Kombinationen, ohne
#     Untergrenze wie in der Thesis
# Die Arbeitspunkte waehlt pruefe_arbeitspunkte.R aus diesen Gittern.
#
# TILT_GRID_CONFIG <- list(
#   z_min = c(0.10, 0.20, 0.30),
#   z_max = c(4.0, 5.0, 6.0),
#   tolerance = c(0.05, 0.10, 0.15),
#   min_points = c(50L, 80L, 120L),
#   seeds = 42L,
#   include_A_reference = TRUE,
#   primary_zone = "zone_1m",
#   max_match_distance = 2.0
# )
stop("Zusatzgitter (--parameter-grid) ist deaktiviert (23.10.2026): z_min und Obergrenze sind im ",
     "Kalibriergitter von Schritt A2; siehe _lauf/parameter_grid/grid_config.R", call. = FALSE)
