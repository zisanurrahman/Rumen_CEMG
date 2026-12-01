## RF rumen composition (abundance legitimate here) + unclassified context.
SUPPRESS_CHECK <- TRUE
source("stats_R/00_common.R")
Bout <- file.path(OUT,"trackB"); dir.create(Bout, showWarnings=FALSE, recursive=TRUE)
wb <- function(x,f) fwrite(x, file.path(Bout,f), sep="\t")
full_relab <- function(m,kind){ if(kind=="counts"){cs<-colSums(m);cs[cs==0]<-1; sweep(m,2,cs,"/")*100} else m }
top_rf <- function(M,kind,tag,n=30){
  R <- full_relab(align(M, meta$sample), kind)[, RFS, drop=FALSE]
  mn <- sort(rowMeans(R), decreasing=TRUE)
  dt <- data.table(feature=names(mn)[1:min(n,length(mn))], mean_relab_RF=round(head(mn,n),4),
                   prevalence=round(rowMeans(R[names(head(mn,n)),,drop=FALSE]>0),3))
  wb(dt, sprintf("RF_top%d_%s.tsv", n, tag)); dt
}
for (nm in c("mpa_species","mpa_genus","krk_species","krk_genus")){
  d <- switch(nm, mpa_species=list(mpa$sp_relab,"relab"), mpa_genus=list(mpa$ge_relab,"relab"),
                  krk_species=list(krk$sp,"counts"), krk_genus=list(krk$ge,"counts"))
  top_rf(d[[1]], d[[2]], nm)
}
sm <- fread(file.path(INP,"compiled_summary.tsv"))
krk_rf <- sm[sample %in% RFS, mean(pct_classified)]
mpa_rf <- mean(unclass[sample %in% RFS, unclassified_relab])
ctx <- data.table(metric=c("Kraken_pct_classified_RF_mean","Kraken_pct_UNCLASSIFIED_RF_mean",
                            "MetaPhlAn_pct_UNCLASSIFIED_RF_mean"),
                  value=round(c(krk_rf, 100-krk_rf, mpa_rf),2))
wb(ctx, "RF_unclassified_context.tsv")
cat("=== RF composition done ===\n"); print(ctx)
