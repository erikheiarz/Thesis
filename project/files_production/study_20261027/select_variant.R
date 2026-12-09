# Ranking uses coverage first and errors on identical field IDs among finalists.
select_variant <- function(counts,pairs,method,filter=NULL,area="application") {
  d <- counts[counts$method==method & counts$area==area,,drop=FALSE]
  if(!is.null(filter)) d <- d[d$preprocessing==filter,,drop=FALSE]
  stopifnot(nrow(d)>0,!anyDuplicated(d$run))
  ids <- lapply(d$run,function(k) {
    p <- pairs[pairs$run==k,,drop=FALSE]
    sort(unique(p$field_id[is.finite(p$tilt_field)&is.finite(p$tilt_zone_1m)]))
  })
  d$field_n <- lengths(ids); eligible <- d$field_n==max(d$field_n)
  common <- Reduce(intersect,ids[eligible])
  if(length(common)<2L) stop("Keine automatische Auswahl: weniger als zwei gemeinsame Feldbaeume bei maximaler Abdeckung fuer ",method," ",filter)
  d$eligible <- eligible; d$selection_field_ids <- paste(common,collapse=";")
  d$selection_n <- length(common); d$selection_rmse <- d$selection_mae <- NA_real_
  for(i in which(eligible)) {
    p <- pairs[pairs$run==d$run[i]&pairs$field_id %in% common,,drop=FALSE]
    stopifnot(nrow(p)==length(common),!anyDuplicated(p$field_id))
    e <- p$tilt_zone_1m-p$tilt_field
    d$selection_rmse[i] <- sqrt(mean(e^2)); d$selection_mae[i] <- mean(abs(e))
  }
  # Round-off equality only; this is not a scientific equivalence margin.
  order_ <- order(!d$eligible,round(d$selection_rmse,8),round(d$selection_mae,8),-d$n_stems,d$run,na.last=TRUE)
  d$rank <- match(seq_len(nrow(d)),order_); d$selected <- d$rank==1L
  d
}
