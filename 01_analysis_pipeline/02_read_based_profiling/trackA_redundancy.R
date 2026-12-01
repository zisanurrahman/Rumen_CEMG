## TRACK A4 - media redundancy: cluster/ordinate media by enrichment profile; diversity accumulation.
SUPPRESS_CHECK <- TRUE
source("stats_R/00_common.R")
suppressMessages(library(vegan))
Aout <- file.path(OUT,"trackA"); dir.create(Aout, showWarnings=FALSE, recursive=TRUE)
wa <- function(x,f) fwrite(x, file.path(Aout,f), sep="\t")

med_of <- function(cols) as.character(meta[match(cols, sample), medium])
to_relab <- function(m, kind){ m<-align(m,CEMG); if(kind=="counts"){cs<-colSums(m);cs[cs==0]<-1;m<-sweep(m,2,cs,"/")*100}; m }
medium_mean <- function(M){ mv<-med_of(colnames(M)); t(sapply(MEDIA,function(md){s<-which(mv==md); if(!length(s)) rep(0,nrow(M)) else rowMeans(M[,s,drop=FALSE])})) } # media x feat
clr <- function(X){ ps <- min(X[X>0])/2; X<-X+ps; L<-log(X); sweep(L,1,rowMeans(L),"-") }

redundancy <- function(M, tag, plot=FALSE){
  G <- medium_mean(M)                      # media x feat (mean relab)
  G <- G[, colSums(G)>0, drop=FALSE]
  ## distances between media
  bc <- vegdist(G, method="bray")
  ait<- dist(clr(G), method="euclidean")
  as.data.table(as.matrix(bc), keep.rownames="medium") |> wa(sprintf("A4_%s_braycurtis.tsv",tag))
  as.data.table(as.matrix(ait),keep.rownames="medium") |> wa(sprintf("A4_%s_aitchison.tsv",tag))
  ## clustering (ward.D2) + cut
  hb <- hclust(bc,"ward.D2"); ha <- hclust(ait,"ward.D2")
  k <- 4
  cl <- data.table(medium=MEDIA,
                   cluster_bray=cutree(hb,k)[MEDIA], cluster_aitchison=cutree(ha,k)[MEDIA])
  wa(cl, sprintf("A4_%s_media_clusters.tsv",tag))
  ## PCoA (Aitchison)
  pc <- cmdscale(ait, k=2, eig=TRUE)
  eig <- pc$eig; ve <- round(100*eig[1:2]/sum(eig[eig>0]),1)
  pco <- data.table(medium=MEDIA, Axis1=pc$points[,1], Axis2=pc$points[,2])
  wa(pco, sprintf("A4_%s_pcoa_aitchison.tsv",tag))
  ## diversity accumulation (greedy set cover on presence: taxon captured if mean relab>0 in medium)
  pres <- G>0
  remaining <- MEDIA; captured <- rep(FALSE, ncol(pres)); acc <- list(); step<-0
  while(length(remaining)>0){
    gains <- sapply(remaining, function(md) sum(pres[md,] & !captured))
    pick <- remaining[which.max(gains)]; step<-step+1
    captured <- captured | pres[pick,]
    acc[[step]] <- data.table(step=step, medium_added=pick, new_taxa=max(gains), cumulative_taxa=sum(captured))
    remaining <- setdiff(remaining, pick)
  }
  wa(rbindlist(acc), sprintf("A4_%s_greedy_accumulation.tsv",tag))
  ## per-medium unique taxa (captured only by that medium)
  uniq <- sapply(MEDIA, function(md) sum(pres[md,] & colSums(pres)==1))
  rich <- rowSums(pres)
  wa(data.table(medium=MEDIA, richness=rich[MEDIA], unique_taxa=uniq[MEDIA]), sprintf("A4_%s_medium_richness_unique.tsv",tag))
  if(plot){
    pdf(file.path(Aout, sprintf("A4_%s_redundancy.pdf",tag)), width=11, height=5)
    par(mfrow=c(1,2), mar=c(7,4,3,1))
    plot(ha, main=paste0(tag," — media clustering (Aitchison, ward.D2)"), xlab="", sub="")
    plot(pco$Axis1, pco$Axis2, pch=19, col="steelblue",
         xlab=sprintf("PCoA1 (%.1f%%)",ve[1]), ylab=sprintf("PCoA2 (%.1f%%)",ve[2]),
         main=paste0(tag," — media PCoA (Aitchison)"))
    text(pco$Axis1, pco$Axis2, MEDIA, pos=3, cex=0.8)
    dev.off()
  }
  invisible(list(acc=rbindlist(acc)))
}

for (nm in c("mpa_species","mpa_genus","krk_species","krk_genus")){
  d <- switch(nm, mpa_species=list(mpa$sp_relab,"relab"), mpa_genus=list(mpa$ge_relab,"relab"),
                  krk_species=list(krk$sp,"counts"), krk_genus=list(krk$ge,"counts"))
  M <- to_relab(d[[1]], d[[2]])
  r <- redundancy(M, nm, plot = nm %in% c("mpa_genus","krk_genus"))
  cat("\n==",nm,"greedy accumulation:\n"); print(r$acc)
}
cat("\n=== A4 done ===\n"); print(list.files(Aout, pattern="^A4_"))
