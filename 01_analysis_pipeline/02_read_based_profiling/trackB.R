## TRACK B - CEMG vs RF: DETECTION/OCCURRENCE + RICHNESS (no abundance DA between CEMG and RF).
SUPPRESS_CHECK <- TRUE
source("stats_R/00_common.R")
Bout <- file.path(OUT,"trackB"); dir.create(Bout, showWarnings=FALSE, recursive=TRUE)
wb <- function(x,f) fwrite(x, file.path(Bout,f), sep="\t")
THR <- c(0.001, 0.01, 0.1)      # relative-abundance detection thresholds (%)

full_relab <- function(m,kind){ if(kind=="counts"){cs<-colSums(m);cs[cs==0]<-1; sweep(m,2,cs,"/")*100} else m }
cow_cols <- function(cw, ty) meta[cow==cw & type==ty, sample]

occ_one <- function(M, kind, tag){
  R <- full_relab(align(M, meta$sample), kind)          # feat x 107
  rich <- list(); twoby <- list(); conly_counts <- matrix(0, nrow(R), length(THR), dimnames=list(rownames(R), paste0("thr",THR)))
  for (ti in seq_along(THR)){ thr<-THR[ti]
    Cp <- sapply(COWS, function(cw){ cc<-cow_cols(cw,"CEMG"); if(!length(cc)) return(rep(FALSE,nrow(R))); rowSums(R[,cc,drop=FALSE]>=thr)>0 })
    Rp <- sapply(COWS, function(cw){ rc<-cow_cols(cw,"RF");   if(!length(rc)) return(rep(FALSE,nrow(R))); R[,rc,drop=FALSE]>=thr })
    dimnames(Cp)<-dimnames(Rp)<-list(rownames(R),COWS)
    ## B4 richness per cow
    rich[[ti]] <- data.table(threshold=thr, cow=COWS, CEMG_cumulative=colSums(Cp), RF=colSums(Rp))
    ## B2 2x2 per cow
    tb <- rbindlist(lapply(COWS, function(cw){
      c<-Cp[,cw]; r<-Rp[,cw]
      data.table(threshold=thr, cow=cw, CEMG_only=sum(c&!r), RF_only=sum(!c&r), shared=sum(c&r),
                 CEMG_total=sum(c), RF_total=sum(r))
    }))
    twoby[[ti]] <- tb
    ## B3 CEMG-only per taxon: count cows where present in CEMG but not RF
    conly_counts[,ti] <- rowSums(Cp & !Rp)
  }
  rich <- rbindlist(rich); twoby <- rbindlist(twoby)
  wb(rich,  sprintf("B_%s_richness_per_cow.tsv", tag))
  wb(twoby, sprintf("B2_%s_occurrence_2x2_per_cow.tsv", tag))
  ## B4 paired Wilcoxon (CEMG vs RF) per threshold
  wil <- rbindlist(lapply(THR, function(thr){
    d<-rich[threshold==thr]; wt<-suppressWarnings(wilcox.test(d$CEMG_cumulative, d$RF, paired=TRUE))
    data.table(threshold=thr, n=nrow(d), median_CEMG=median(d$CEMG_cumulative), median_RF=median(d$RF),
               median_diff=median(d$CEMG_cumulative-d$RF), V=unname(wt$statistic), p_value=wt$p.value)
  }))
  wb(wil, sprintf("B4_%s_richness_wilcoxon.tsv", tag))
  ## B3 headline: CEMG-only taxa (recovered by enrichment, below detection in RF), by #cows at thr=0.01%
  ti <- which(THR==0.01)
  co <- data.table(feature=rownames(R), n_cows_CEMG_only=conly_counts[,ti])[n_cows_CEMG_only>0][order(-n_cows_CEMG_only)]
  wb(co, sprintf("B3_%s_CEMGonly_taxa_by_ncows_thr0.01.tsv", tag))
  ## overall 2x2 summary (sum across cows) per threshold
  ov <- twoby[, .(CEMG_only=sum(CEMG_only), RF_only=sum(RF_only), shared=sum(shared)), by=threshold]
  list(tag=tag, wil=wil, overall=ov,
       headline=data.table(tag=tag, thr=0.01, cemg_only_in_ge5_cows=sum(co$n_cows_CEMG_only>=5),
                           cemg_only_in_all9=sum(co$n_cows_CEMG_only==9)))
}

res <- list()
for (nm in c("mpa_species","mpa_genus","krk_species","krk_genus")){
  d <- switch(nm, mpa_species=list(mpa$sp_relab,"relab"), mpa_genus=list(mpa$ge_relab,"relab"),
                  krk_species=list(krk$sp,"counts"), krk_genus=list(krk$ge,"counts"))
  res[[nm]] <- occ_one(d[[1]], d[[2]], nm)
}
cat("=== TRACK B done ===\n")
for (nm in names(res)){
  cat("\n--",nm,"— richness Wilcoxon:\n"); print(res[[nm]]$wil)
  cat("   overall 2x2 (summed over cows):\n"); print(res[[nm]]$overall)
  cat("   headline:\n"); print(res[[nm]]$headline)
}
print(list.files(Bout))
