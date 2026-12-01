## TRACK A3 - differential enrichment ACROSS MEDIA (compositional DA; within CEMG).
## Spec: MaAsLin2 CLR, fixed=medium (categorical, ref=BHI), random=cow.  Cross-check: ANCOM-BC2 (group=medium).
SUPPRESS_CHECK <- TRUE
source("stats_R/00_common.R")
suppressMessages({library(Maaslin2); library(ANCOMBC); library(phyloseq)})
Aout <- file.path(OUT,"trackA"); ML <- file.path(Aout,"maaslin2"); dir.create(ML, showWarnings=FALSE, recursive=TRUE)
wa <- function(x,f) fwrite(x, file.path(Aout,f), sep="\t")
cemg_meta <- as.data.frame(meta[type=="CEMG", .(sample, cow=as.character(cow), medium=as.character(medium))])
rownames(cemg_meta) <- cemg_meta$sample
prep_counts <- function(m, minprev=0.10){ M<-align(m,CEMG); M[rowSums(M>0) >= ceiling(minprev*ncol(M)), , drop=FALSE] }

maaslin_medium <- function(M, level){        # single categorical model, ref=BHI
  dat <- as.data.frame(t(M)); mdf <- cemg_meta[colnames(M),]; mdf$medium <- factor(mdf$medium, levels=MEDIA)
  od <- file.path(ML, level); dir.create(od, showWarnings=FALSE, recursive=TRUE)
  Maaslin2(input_data=dat, input_metadata=mdf, output=od,
           fixed_effects="medium", random_effects="cow", reference="medium,BHI",
           normalization="CLR", transform="NONE", analysis_method="LM",
           min_prevalence=0, min_abundance=0, plot_heatmap=FALSE, plot_scatter=FALSE,
           save_models=FALSE, cores=8)
  ar <- fread(file.path(od,"all_results.tsv"))
  ar <- ar[metadata=="medium", .(medium=value, feature, coef, stderr, pval, qval)]
  ar[, direction := ifelse(coef>0,"enriched","depleted")]
  ar
}

res_all <- list()
for (lv in c("genus","species")){
  M <- prep_counts(if(lv=="genus") krk$ge else krk$sp)
  cat(sprintf("[MaAsLin2] %s: %d features x %d CEMG samples (ref=BHI)\n", lv, nrow(M), ncol(M)))
  ar <- maaslin_medium(M, lv)
  wa(ar, sprintf("A3_krk_%s_maaslin2_medium_vs_BHI_all.tsv", lv))
  enr <- ar[direction=="enriched" & qval<0.05][order(medium,-coef)]
  wa(enr, sprintf("A3_krk_%s_maaslin2_enriched_vs_BHI.tsv", lv))
  res_all[[lv]] <- enr
  cat("  enriched vs BHI (q<0.05) per medium:\n"); print(enr[, .N, by=medium])
}

cat("[ANCOM-BC2] genus, group=medium (global + medium vs BHI) ...\n")
Mg <- prep_counts(krk$ge)
ps <- phyloseq(otu_table(Mg, taxa_are_rows=TRUE), sample_data(cemg_meta[colnames(Mg), c("cow","medium")]))
sample_data(ps)$medium <- factor(sample_data(ps)$medium, levels=MEDIA); sample_data(ps)$cow <- factor(sample_data(ps)$cow)
ab <- tryCatch(ancombc2(data=ps, fix_formula="medium", rand_formula="(1|cow)", group="medium",
        global=TRUE, pairwise=FALSE, dunnet=FALSE, prv_cut=0.10, p_adj_method="BH", alpha=0.05,
        n_cl=8, verbose=FALSE), error=function(e){message("ANCOMBC2 fail: ",e$message); NULL})
if (!is.null(ab)){
  g <- as.data.table(ab$res_global); setnames(g, 1, "feature"); wa(g, "A3_krk_genus_ancombc2_global.tsv")
  dcol <- grep("^diff", names(g), value=TRUE)[1]; sig_glob <- g[get(dcol)==TRUE, feature]
  cat("  ANCOM-BC2 globally-significant genera:", length(sig_glob), "\n")
  eg <- res_all[["genus"]]
  if (!is.null(eg) && nrow(eg)){ eg[, ancombc2_global_sig := feature %in% sig_glob]
    wa(eg, "A3_krk_genus_enriched_vs_BHI.tsv")
    cat("  MaAsLin2 genus-enriched corroborated by ANCOM-BC2 global:", sum(eg$ancombc2_global_sig),"/",nrow(eg),"\n") }
} else cat("  ANCOM-BC2 failed.\n")
cat("=== A3 done ===\n"); print(list.files(Aout, pattern="^A3_"))
