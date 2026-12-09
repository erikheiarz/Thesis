source("files_production/study_20261027/variants.R")
stopifnot(exists("STUDY_FILTER"),STUDY_FILTER %in% c("CSF","MCC"))
choice <- read.csv(variant_out("comparison","method_choice.csv"))
if(!all(choice$b_supported)) stop("B ist nach dem vorab festgelegten Vergleich nicht durchgehend gegenueber A gestuetzt. Vor Mikrorelief ist eine fachliche Entscheidung erforderlich; siehe method_choice.csv.")
best <- read.csv(variant_out("comparison","best_by_dtm.csv"),stringsAsFactors=FALSE)
selected <- best[best$method=="B"&best$preprocessing==paste0(STUDY_FILTER,"-TIN"),,drop=FALSE]
stopifnot(nrow(selected)==1L)
STEM_BASE <- selected$csv; DTM_PATH_MAIN <- selected$dtm
stem_dir <- dirname(STEM_BASE); input <- file.path(stem_dir,"matched_stemonly_vs_field.csv")
case <- STUDY_FILTER
source_files <- list.files("files_production/rq3_microrelief",pattern="\\.R$",full.names=TRUE)
inputs <- c(STEM_BASE,input,DTM_PATH_MAIN,"data/GNSS/DT_s2/2023-07-26_DT_S2.xlsx",source_files,
 "files_production/config_production.R","files_production/dtm_rezept.R",
 "files_production/study_20261027/run_microrelief_dtm.R",variant_out("comparison","best_by_dtm.csv"),
 variant_out("comparison","method_choice.csv"))
indexfile <- variant_out("microrelief","run_index.csv")
index <- if(file.exists(indexfile)) read.csv(indexfile,stringsAsFactors=FALSE) else data.frame(case=character(),path=character())
prior <- index$path[index$case==case]; reuse <- FALSE
if(length(prior)==1L&&file.exists(file.path(prior,"case_inputs.csv.outputs.csv")))
  reuse <- study_reuse(inputs,file.path(prior,"case_inputs.csv"),
                       read.csv(file.path(prior,"case_inputs.csv.outputs.csv"),colClasses="character")$path)
if(reuse) cat("Gepruefter Mikrorelief-Lauf bleibt erhalten:",prior,"\n") else {
  RUN_TAG <- file.path(case,format(Sys.time(),"%Y%m%d_%H%M%S"))
  RQ3_OUTPUT_ROOT <- variant_out("microrelief"); run <- file.path(RQ3_OUTPUT_ROOT,RUN_TAG)
  MASTER_CSV <- file.path(run,"field","master_field_lidar.csv")
  PATH_OVERRIDE <- list(out_stem_only=stem_dir,out_matched=dirname(MASTER_CSV))
  if(STUDY_FILTER=="MCC") DTM_RECIPE_OVERRIDE <- as.list(read.csv(reference_out("MCC_TIN","dtm_recipe.csv")))
  STAGES <- c(s0_feldabgleich=TRUE,s1_terrain=TRUE,s2_hauptanalyse=TRUE,
              s3_feldvalid=TRUE,s4_robustheit=TRUE,s5_regression=TRUE,s6_abbildungen=FALSE)
  source("files_production/rq3_microrelief/run_rq3.R")
  if(any(CH$ergebnis=="ABWEICHUNG")) stop("Mikrorelief-Konsistenzpruefung fehlgeschlagen: ",run)
  RUN_DIR <- run; OUT <- run; DTM_PATH <- DTM_PATH_MAIN; STEM_CSV <- STEM_BASE; PUB_DIR <- file.path(run,"publication")
  source("files_production/rq3_microrelief/microrelief_scale_evidence.R")
  RUN_DIR <- run; source("files_production/rq3_microrelief/microrelief_console_values.R")
  RUN_DIR <- run; PUB_OUT <- file.path(run,"publication"); WERK_OUT <- run
  source("files_production/rq3_microrelief/plots_mikrorelief.R")
  study_save_run(inputs,file.path(run,"case_inputs.csv"),list.files(run,recursive=TRUE,full.names=TRUE))
  index <- rbind(index[index$case!=case,,drop=FALSE],data.frame(case=case,path=run))
  dir.create(dirname(indexfile),recursive=TRUE,showWarnings=FALSE);write.csv(index,indexfile,row.names=FALSE)
}
