## Fig. S2: Kraken2 public rumen DB, GTDB genera, >= 0.1%.
## A) per-plate genus richness, CEMG plates (n = 98) vs RF (n = 9); B) cumulative genus richness as an animal's plates are
## combined (mean over 1,000 random plate orders, one line per cow), dashed = median RF richness.
args <- commandArgs(FALSE); me <- normalizePath(sub("--file=", "", args[grep("--file=", args)]))
HERE <- dirname(me); FIGDIR <- dirname(HERE); SD <- file.path(FIGDIR, "source_data")
source(file.path(dirname(FIGDIR), "_common", "theme.R"))
pp <- fread(file.path(SD, "FigS2A_perplate_richness.tsv"))
cu <- fread(file.path(SD, "FigS2_richness_per_cow.tsv"))
stopifnot(nrow(pp) == 107, sum(pp$type == "CEMG") == 98, nrow(cu) == 9)
pp[, lab := factor(ifelse(type == "CEMG", "CEMG\n(n = 98)", "RF\n(n = 9)"), levels = c("CEMG\n(n = 98)", "RF\n(n = 9)"))]
set.seed(1)
pA <- ggplot(pp, aes(lab, genera, fill = type)) + geom_boxplot(outlier.shape = NA, width = 0.55, alpha = FILL_A) +
  geom_jitter(width = 0.12, height = 0, size = 1.2, alpha = 0.45, colour = "grey30") +
  scale_fill_manual(values = COL, guide = "none") + labs(x = "Metagenome Type", y = "Genus richness per plate (≥0.1%)") + th_big
cl <- melt(cu, id.vars = c("cow", "RF_genera"), measure.vars = paste0("k", 1:11), variable.name = "k", value.name = "g")
cl[, k := as.integer(sub("k", "", k))]; cl <- cl[!is.na(g)]
rfm <- median(cu$RF_genera)
pB <- ggplot(cl, aes(k, g, group = cow)) + geom_line(colour = COL[["CEMG"]], alpha = 0.6, linewidth = 0.7) +
  geom_hline(yintercept = rfm, linetype = "dashed", colour = "#7570B3", linewidth = 0.8) +
  annotate("text", x = 11, y = rfm, label = paste0("RF median (", rfm, ")"), hjust = 1, vjust = 1.5, colour = "#7570B3", size = 3.2) +
  scale_x_continuous(breaks = 1:11) + labs(x = "Number of CEMG plates combined", y = "Cumulative genus richness (≥0.1%)") + th_big
p <- (pA | pB) + plot_layout(widths = c(1, 1.4)) + tagz
save_fig(p, FIGDIR, "FigS2", 7.2, 3.8)
## print the plotted numbers
cat("RF median:", rfm, "\n"); n <- suppressWarnings(as.numeric(cu$plates_needed_median_over_orders))
cat("plates needed (median over orders) per cow:", cu$plates_needed_median_over_orders, "; median", median(n, na.rm = TRUE), "range", range(n, na.rm = TRUE), "\n")
cat("per-plate median CEMG", median(pp[type == "CEMG"]$genera), "RF", median(pp[type == "RF"]$genera), "\n")
