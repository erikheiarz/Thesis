# =============================================================================
# PRUEFUNG DER SEGMENTIERUNG VOR DER STAMMDETEKTION
# -----------------------------------------------------------------------------
# Liest das Parametergitter von phase2b_segmentation_quality.R und prueft die
# Li2012-Einstellung, mit der phase1_2_preprocessing.R segmentiert: Sie muss
# alle GNSS-Baeume finden. Dieselbe Einstellung muss auf der
# Anwendungsflaeche (config_production.R) und im Subsampling
# (phase5_subsampling_clean_en.R) stehen. Bricht sonst ab.
#
# Aufruf aus dem Projektwurzelverzeichnis project_val:
#     Rscript files/pruefe_segmentierung.R
# =============================================================================
DIR_2B <- "outputs/A1_vorverarbeitung/phase2b"

li_call <- function(datei, ziel) {
  t <- paste(readLines(datei, encoding = "UTF-8", warn = FALSE), collapse = "\n")
  m <- regmatches(t, gregexpr(sprintf("(?m)^[ \\t]*%s <- (lidR::)?li2012\\(([^)]*)\\)", ziel), t, perl = TRUE))[[1]]
  if (length(m) != 1) stop("Li2012-Aufruf nicht eindeutig in ", datei, call. = FALSE)
  e <- parse(text = sub("^[^(]*", "li2012", m))[[1]]
  unlist(lapply(as.list(e)[-1], eval))
}
cfg <- new.env()
for (x in parse("../project/files_production/config_production.R"))
  if (is.call(x) && identical(x[[1]], as.name("<-")) && is.symbol(x[[2]]) && grepl("^LI2012_", as.character(x[[2]])))
    eval(x, cfg)

kal <- li_call("files/phase1_2_preprocessing.R", "algo_li")
sub5 <- li_call("files/phase5_subsampling_clean_en.R", "SEG_ALGO")
anw <- c(dt1 = cfg$LI2012_DT1, dt2 = cfg$LI2012_DT2, Zu = cfg$LI2012_ZU, R = cfg$LI2012_R,
         hmin = cfg$LI2012_HMIN, speed_up = cfg$LI2012_SPEED)

g  <- read.csv(file.path(DIR_2B, "grid_results_ranked.csv"))
li <- g[g$algo == "Li2012", ]
used <- li[li$dt1 == kal[["dt1"]] & li$dt2 == kal[["dt2"]] & li$Zu == kal[["Zu"]] & li$R == kal[["R"]] &
             li$hmin == kal[["hmin"]] & li$speed_up == kal[["speed_up"]], ]
best_li <- li[which.min(li$rank), ]
best <- g[which.min(g$rank), ]

tab <- data.frame(
  zeile = c("verwendet (phase1_2)", "beste Li2012", "beste insgesamt"),
  algo = c("Li2012", "Li2012", best$algo),
  param_id = c(used$param_id[1], best_li$param_id, best$param_id),
  rang = c(used$rank[1], best_li$rank, best$rank),
  TP = c(used$TP[1], best_li$TP, best$TP),
  FN = c(used$FN[1], best_li$FN, best$FN),
  FP = c(used$FP[1], best_li$FP, best$FP),
  F1 = c(used$F1[1], best_li$F1, best$F1),
  n_trees = c(used$n_trees[1], best_li$n_trees, best$n_trees))
write.csv(tab, file.path(DIR_2B, "segmentierung_pruefung.csv"), row.names = FALSE)
print(tab, row.names = FALSE)

if (!isTRUE(all.equal(kal[names(anw)], anw)) || !isTRUE(all.equal(kal[names(sub5)], sub5)))
  stop("Li2012-Einstellung unterscheidet sich zwischen Kalibrierflaeche, Anwendungsflaeche und Subsampling", call. = FALSE)
if (nrow(used) != 1 || used$FN != 0)
  stop("Verwendete Li2012-Einstellung findet nicht alle GNSS-Baeume", call. = FALSE)
cat(sprintf("[ok] Li2012 %s findet %d von %d GNSS-Baeumen (Rang %d von %d im Gitter)\n",
            used$param_id, used$TP, used$TP + used$FN, used$rank, nrow(g)))
