source("files_production/study_20261028/common.R")
suppressPackageStartupMessages(library(ggplot2))
out<-extension_out("publication");dir.create(out,recursive=TRUE,showWarnings=FALSE)
nodes<-data.frame(x=c(0,-1.5,1.5,0,-1.5,1.5,1.5,1.5,-1.5,0),
 y=c(8,7,7,6,5,5,4,3,3,1.5),label=c(
 "Fixed UAV footprint and field IDs\nCSF-TIN and MCC-TIN",
 "A main calibration\nLi2012: 24 cases\nNative RANSAC and PCA variants",
 "B calibration\nExisting full parameter grid\nRecorded coverage / count rule",
 "Calibration selection\nCoverage first; common-field errors",
 "Subsampling\nOwn calibration winner per method\nOwn full-density reference",
 "Application\nRetained Li2012 A and B variants\nRetrospective parameter comparison",
 "A/B application comparison\nCommon field IDs and coverage",
 "B microrelief, both DTMs\nOnly with supporting A/B evidence",
 "Separate ALS transfer experiment\nCSF/MCC; TIN/KNN-IDW\nFixed UAV B reference",
 "Updated methods, results and discussion\nFull variants and provenance in appendix"))
edges<-data.frame(from=c(1,1,2,3,4,4,6,7,5,8,9),to=c(2,3,4,4,5,6,7,8,10,10,10))
edges$x<-nodes$x[edges$from];edges$y<-nodes$y[edges$from]-.36
edges$xend<-nodes$x[edges$to];edges$yend<-nodes$y[edges$to]+.39
edges<-edges[!(edges$from==5L & edges$to==10L),]
sub_path<-data.frame(x=c(-1.5,-3.1,-3.1,0),y=c(4.64,4.1,1.89,1.89))
p<-ggplot()+geom_segment(data=edges,aes(x,y,xend=xend,yend=yend),colour="grey50",
 arrow=grid::arrow(length=grid::unit(1.7,"mm")))+
 geom_path(data=sub_path,aes(x,y),colour="grey50",arrow=grid::arrow(length=grid::unit(1.7,"mm")))+
 geom_label(data=nodes,aes(x,y,label=label),size=4.3,lineheight=1.1,fill="white")+
 coord_cartesian(xlim=c(-3.4,3.4),ylim=c(.8,8.5),clip="off")+theme_void()
ggsave(file.path(out,"F0_workflow.png"),p,width=22,height=23,units="cm",dpi=300,bg="white")
ggsave(file.path(out,"F0_workflow.pdf"),p,width=22,height=23,units="cm",device=grDevices::cairo_pdf)
writeLines(c("flowchart TD","DTM[Fixed UAV footprint: CSF-TIN and MCC-TIN] --> AC[A main calibration: Li2012 24]",
 "DTM --> BC[B existing calibration grid]","AC --> CAL[Calibration workflow selection]","BC --> CAL",
 "CAL --> SUB[Subsampling: own calibration winner and full-density reference]",
 "CAL --> APP[Retained Li2012 A application and B variants]","APP --> AB[A/B common-field comparison]",
 "AB --> MICRO[B microrelief: both DTMs, conditional on evidence]",
 "ALS[Separate ALS transfer: CSF/MCC and fixed UAV reference] --> CH[Updated chapters]",
 "SUB --> CH","MICRO --> CH"),file.path(out,"workflow.mmd"))
