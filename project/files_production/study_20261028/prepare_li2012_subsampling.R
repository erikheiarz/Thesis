# Select within the fixed Li2012 main method; Dalponte remains supplementary.
source("files_production/study_20261028/common.R")
policy<-"../_lauf/HAUPTAUSWERTUNG_LI2012_20261028.json"
stopifnot(isTRUE(jsonlite::fromJSON(policy)$li2012_downstream_authorized))
li<-collect_variant_a("calibration")
C<-bind_rows(li$counts);C$segmenter<-"li2012";P<-bind_rows(li$pairs)
ranking<-select_variant(C,P,"A",area="calibration");selected<-ranking[ranking$selected,]
stopifnot(nrow(C)==24L,nrow(selected)==1L,selected$segmenter=="li2012")
previous<-read.csv(variant_out("comparison","calibration_selection.csv"))
stopifnot(selected$run %in% previous$run[previous$selected])
out<-extension_out("comparison");dir.create(out,recursive=TRUE,showWarnings=FALSE)
file<-file.path(out,"selected_a_li2012_calibration.csv")
write.csv(ranking,file.path(out,"li2012_calibration_ranking.csv"),row.names=FALSE)
write.csv(selected,file,row.names=FALSE)
study_save_run(unique(c(li$sources,policy,variant_out("comparison","calibration_selection.csv"),extension_sources(),
 "data/GNSS/DT_s2/2023-07-26_DT_S2.xlsx","data/GNSS/DT_s2/s2_DT.csv",
 "files_production/study_20261028/prepare_li2012_subsampling.R")),
 file.path(out,"li2012_selection_inputs.csv"),c(file,file.path(out,"li2012_calibration_ranking.csv")))
print(selected[,c("run","preprocessing","setting","n_stems","field_n","selection_rmse")],row.names=FALSE)
