Sys.getenv_expand <- function(s) { for (v in regmatches(s, gregexpr("\\$\\{[A-Z_]+\\}", s))[[1]]) s <- sub(v, Sys.getenv(gsub("[${}]", "", v)), s, fixed = TRUE); s }
## Shared loader + helpers for read-based analysis (Tracks A & B)
suppressMessages({library(data.table); library(tidyverse)})
BASE <- path.expand(Sys.getenv_expand("${WORK_DIR}/rumen_readbased_analysis"))
INP  <- file.path(BASE, "inputs")
OUT  <- file.path(BASE, "analysis")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

MEDIA <- c("BHI","CBA","FAA","FAA_b","GIFU","M9_cellulose","M9_inulin","M9_xylan","PEA","RM02","YCFAG")
COWS  <- paste0("C", 1:9)

## metadata
meta <- fread(file.path(INP,"metadata.tsv"))
meta[, type := factor(type, levels=c("CEMG","RF"))]
meta[, cow  := factor(cow,  levels=COWS)]
meta[type=="CEMG", medium := factor(medium, levels=MEDIA)]
CEMG <- meta[type=="CEMG", sample]
RFS  <- meta[type=="RF",   sample]

## generic feature-matrix reader (feature col + sample cols) -> numeric matrix [features x samples]
read_feat <- function(path){
  dt <- fread(path, sep="\t", header=TRUE)
  feats <- dt[[1]]; m <- as.matrix(dt[, -1, with=FALSE]); mode(m) <- "numeric"
  rownames(m) <- make.unique(as.character(feats)); m
}
## kraken matrix reader: cols = taxid, <name>, samples...  -> use name as feature, drop taxid
read_kraken <- function(path){
  dt <- fread(path, sep="\t", header=TRUE)
  feats <- dt[[2]]; m <- as.matrix(dt[, -(1:2), with=FALSE]); mode(m) <- "numeric"
  rownames(m) <- make.unique(as.character(feats)); m
}
## align a matrix's columns to a given sample vector (fill missing with 0)
align <- function(m, samps){
  mm <- matrix(0, nrow=nrow(m), ncol=length(samps), dimnames=list(rownames(m), samps))
  common <- intersect(colnames(m), samps); mm[, common] <- m[, common]; mm
}
w <- function(x, f) fwrite(x, file.path(OUT, f), sep="\t")

## load all tables
mpa <- list(
  sp_relab = read_feat(file.path(INP,"mpa_species_relab.tsv")),
  ge_relab = read_feat(file.path(INP,"mpa_genus_relab.tsv")),
  sp_reads = read_feat(file.path(INP,"mpa_species_reads.tsv")),
  ge_reads = read_feat(file.path(INP,"mpa_genus_reads.tsv")))
krk <- list(
  ge = read_kraken(file.path(INP,"compiled_genus_matrix.tsv")),
  sp = read_kraken(file.path(INP,"compiled_species_matrix.tsv")))
unclass <- fread(file.path(INP,"mpa_unclassified.tsv"))

if (sys.nframe()==0 || identical(environment(), globalenv())) {
  cat("=== LOAD CHECK ===\n")
  cat("samples:", nrow(meta), "| CEMG:", length(CEMG), "| RF:", length(RFS), "\n")
  cat("media table (CEMG):\n"); print(table(meta[type=="CEMG", medium]))
  cat("MetaPhlAn: species", nrow(mpa$sp_relab), "x", ncol(mpa$sp_relab),
      "| genus", nrow(mpa$ge_relab), "\n")
  cat("Kraken: genus", nrow(krk$ge), "x", ncol(krk$ge), "| species", nrow(krk$sp), "\n")
  cat("Kraken cols match samples? ", all(meta$sample %in% colnames(krk$ge)), "\n")
  cat("MetaPhlAn cols match samples? ", all(meta$sample %in% colnames(mpa$sp_relab)), "\n")
  cat("RF mean unclassified (MetaPhlAn %):",
      round(mean(unclass[sample %in% RFS, unclassified_relab]),2), "\n")
}
