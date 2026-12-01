## TRACK A - Aim a (media enrichment guidemap): A1 per-medium enrichment profiles, A2 specificity/indicators
## WITHIN CEMG, quantitative relative abundance (valid: measures each medium's enrichment power).
SUPPRESS_CHECK <- TRUE
source("stats_R/00_common.R")
Aout <- file.path(OUT,"trackA"); dir.create(Aout, showWarnings=FALSE, recursive=TRUE)
wa <- function(x,f) fwrite(x, file.path(Aout,f), sep="\t")

## relative-abundance matrix (features x CEMG samples) + medium vector
to_relab <- function(m, kind){ # kind: "relab" already %, "counts" -> TSS %
  m <- align(m, CEMG)
  if (kind=="counts"){ cs <- colSums(m); cs[cs==0] <- 1; m <- sweep(m,2,cs,"/")*100 }
  m
}
med_of <- function(cols) as.character(meta[match(cols, sample), medium])

## ---- A1: per-medium mean relab + prevalence (across cows) ----
medium_mean <- function(M){
  mv <- med_of(colnames(M))
  sapply(MEDIA, function(md){ s <- which(mv==md); if(length(s)==0) rep(0,nrow(M)) else rowMeans(M[,s,drop=FALSE]) })
}
medium_prev <- function(M, thr=0){
  mv <- med_of(colnames(M))
  sapply(MEDIA, function(md){ s<-which(mv==md); if(length(s)==0) rep(0,nrow(M)) else rowMeans(M[,s,drop=FALSE]>thr) })
}

## ---- A2: specificity + IndVal indicators ----
a2_tables <- function(M, tag){
  G  <- medium_mean(M)                 # feat x media  (mean relab)
  Pv <- medium_prev(M, thr=0)          # feat x media  (fidelity/prevalence)
  tot <- rowSums(G)
  keep <- tot>0 & rowSums(M>0)>=3      # detected & present in >=3 plates
  G<-G[keep,,drop=FALSE]; Pv<-Pv[keep,,drop=FALSE]; tot<-tot[keep]
  A  <- G/tot                          # specificity component (share per medium)
  IndVal <- A*Pv                        # De Caceres IndVal (A*B)
  top    <- apply(IndVal,1,which.max)
  topmed <- MEDIA[top]
  top_share <- A[cbind(seq_len(nrow(A)), top)]        # abundance share of top medium
  indval_max<- IndVal[cbind(seq_len(nrow(IndVal)), top)]
  prevtop   <- Pv[cbind(seq_len(nrow(Pv)), top)]
  p <- A; p[p<=0]<-NA; even <- apply(A,1,function(x){x<-x[x>0]; if(length(x)<=1) 0 else -sum(x*log(x))/log(length(MEDIA))})
  nmed_present <- rowSums(G>0)
  cls <- ifelse(top_share>=0.5, "specialist",
         ifelse(nmed_present>=8 & top_share<0.30, "generalist","intermediate"))
  spec <- data.table(feature=rownames(G), top_medium=topmed, top_share=round(top_share,3),
                     indval_max=round(indval_max,3), prev_in_top=round(prevtop,3),
                     evenness=round(even,3), n_media_present=nmed_present, class=cls,
                     mean_relab_top=round(G[cbind(seq_len(nrow(G)),top)],4))[order(-indval_max)]
  wa(spec, sprintf("A2_%s_taxon_specificity.tsv", tag))
  ## indicators per medium (top 25 by IndVal, restricted to that medium as argmax)
  ind <- rbindlist(lapply(MEDIA, function(md){
    idx <- which(topmed==md); if(!length(idx)) return(NULL)
    o <- idx[order(-indval_max[idx])]; o<-head(o,25)
    data.table(medium=md, rank=seq_along(o), feature=rownames(G)[o],
               indval=round(indval_max[o],3), abund_share=round(top_share[o],3),
               prevalence=round(prevtop[o],3), mean_relab=round(G[cbind(o,top[o])],4))
  }))
  wa(ind, sprintf("A2_%s_indicators_per_medium.tsv", tag))
  invisible(list(spec=spec, ind=ind))
}

datasets <- list(
  mpa_species = list(M=mpa$sp_relab, kind="relab"),
  mpa_genus   = list(M=mpa$ge_relab, kind="relab"),
  krk_species = list(M=krk$sp,       kind="counts"),
  krk_genus   = list(M=krk$ge,       kind="counts"))

summ <- list()
for (nm in names(datasets)){
  d <- datasets[[nm]]; M <- to_relab(d$M, d$kind)
  ## A1
  G <- medium_mean(M); P <- medium_prev(M,0)
  a1 <- data.table(feature=rownames(M)); a1 <- cbind(a1, as.data.table(round(G,5)))
  wa(a1, sprintf("A1_%s_medium_mean_relab.tsv", nm))
  a1p <- data.table(feature=rownames(M)); a1p <- cbind(a1p, as.data.table(round(P,3)))
  wa(a1p, sprintf("A1_%s_medium_prevalence.tsv", nm))
  ## A2
  r <- a2_tables(M, nm)
  summ[[nm]] <- r$spec[, .N, by=class]
}
cat("=== A1/A2 done ===\n")
for (nm in names(summ)){ cat("\n--",nm,"class counts:\n"); print(summ[[nm]]) }
cat("\nOutputs in", Aout, "\n"); print(list.files(Aout, pattern="^A[12]_"))
