Sys.getenv_expand <- function(s) { for (v in regmatches(s, gregexpr("\\$\\{[A-Z_]+\\}", s))[[1]]) s <- sub(v, Sys.getenv(gsub("[${}]", "", v)), s, fixed = TRUE); s }
## Fig. S2 on the public rumen Kraken2 DB with GTDB-relabelled genera at >= 0.1%
## (same DB and labelling as revised Fig. 2A/2B). A) per-plate genus richness, CEMG plates (n = 98) vs RF (n = 9);
## B) cumulative genus richness as an animal's plates are combined (mean over 1,000 random plate orders), dashed = median RF.
source(file.path(path.expand(path.expand(Sys.getenv_expand("${ANALYSIS_DIR}/Revision_2026-10-21/scripts"))), "fig_common.R"))
THR <- "0.1"
pp <- fread(file.path(TB, paste0("T4_FigS2A_perplate_public_relabelled_thr", THR, ".tsv")))
cu <- fread(file.path(TB, paste0("T4_FigS2_public_relabelled_thr", THR, ".tsv")))
stopifnot(nrow(pp) == 107, sum(pp$type == "CEMG") == 98, nrow(cu) == 9)
pp[, lab := factor(ifelse(type == "CEMG", "CEMG\n(n=98)", "RF\n(n=9)"), levels = c("CEMG\n(n=98)", "RF\n(n=9)"))]
pA <- ggplot(pp, aes(lab, genera, fill = type)) + geom_boxplot(outlier.shape = NA, width = 0.55, alpha = FILL_A) +
  geom_jitter(width = 0.12, height = 0, size = 1.2, alpha = 0.45, colour = "grey30") +
  scale_fill_manual(values = COL, guide = "none") + labs(x = NULL, y = "Genus richness (≥0.1%)") + th
cl <- melt(cu, id.vars = c("cow", "RF_genera"), measure.vars = paste0("k", 1:11), variable.name = "k", value.name = "g")
cl[, k := as.integer(sub("k", "", k))]; cl <- cl[!is.na(g)]
rfm <- median(cu$RF_genera)
pB <- ggplot(cl, aes(k, g, group = cow)) + geom_line(colour = COL[["CEMG"]], alpha = 0.6, linewidth = 0.7) +
  geom_hline(yintercept = rfm, linetype = "dashed", colour = "#7570B3", linewidth = 0.8) +
  annotate("text", x = 11, y = rfm, label = paste0("RF median (", rfm, ")"), hjust = 1, vjust = 1.5, colour = "#7570B3", size = 2.8) +
  scale_x_continuous(breaks = 1:11) + labs(x = "Number of CEMG plates combined", y = "Cumulative genus richness (≥0.1%)") + th
p <- (pA | pB) + plot_layout(widths = c(1, 1.4)) + tagz
save3(p, "FigS2_revised_public_relabelled_ge0.1pct", 6.2, 3.2, 300)
