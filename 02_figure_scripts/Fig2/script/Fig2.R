## Fig. 2: community recovery by CEMG vs paired direct metagenomes (RF).
## Reads only ../source_data; values are the analysis output tables
## (p value from FigS1_wilcoxon_exact.tsv, exact paired Wilcoxon).
get_dir <- function() { a <- grep("^--file=", commandArgs(FALSE), value = TRUE); if (length(a)) dirname(normalizePath(sub("^--file=", "", a))) else getwd() }
SD <- normalizePath(file.path(get_dir(), "..")); ROOT <- normalizePath(file.path(SD, ".."))
source(file.path(ROOT, "_common", "theme.R")); src <- function(f) fread(file.path(SD, "source_data", f))

## A-B: genus, Kraken2 public rumen DB, GTDB-relabelled, >= 0.1% of genus-assigned reads
ab <- src("Fig2AB_values.tsv")
stopifnot(nrow(ab) == 9, median(ab$CEMG_cumulative) == 71, median(ab$RF) == 42)
wt <- src("FigS1_wilcoxon_exact.tsv")[level == "genus" & labelling == "relabelled" & threshold == 0.1]
stopifnot(nrow(wt) == 1, round(wt$p_wilcoxon_exact, 4) == 0.0039)
pA <- paired_plot(data.table(cow = ab$cow, CEMG = ab$CEMG_cumulative, RF = ab$RF), "Genera detected (≥0.1%)",
                  paste0("paired Wilcoxon ", pfmt(wt$p_wilcoxon_exact)))
pB <- stack_plot(ab[, .(cow, CEMG_only, shared, RF_only)], "Genera (≥0.1%, Kraken2)")
## C-D: species, MetaPhlAn4 (% of all reads incl. unclassified)
cd <- src("Fig2CD_mpa_species_2x2.tsv")
pC <- stack_plot(cd[threshold == 0.01, .(cow, CEMG_only, shared, RF_only)], "Species (≥0.01%, MetaPhlAn4)")
pD <- stack_plot(cd[threshold == 0.1,  .(cow, CEMG_only, shared, RF_only)], "Species (≥0.1%, MetaPhlAn4)")
## E: uncharacterized (uSGB) share of CEMG-only and RF-only species at >= 0.01%
e <- melt(src("Fig2E_uncharacterized_pct.tsv"), id.vars = "cow", variable.name = "grp", value.name = "pct")
e[, grp := factor(ifelse(grp == "CEMG_only_pct", "CEMG-only species", "RF-only species"), levels = c("CEMG-only species", "RF-only species"))]
pE <- ggplot(e, aes(cow, pct, fill = grp)) + geom_col(position = position_dodge(width = 0.8), width = 0.75, alpha = FILL_A) +
  scale_fill_manual(values = c("CEMG-only species" = COL[["CEMG"]], "RF-only species" = COL[["RF"]])) +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.02))) + labs(x = NULL, y = "Uncharacterized species (%)")
## F: mean % reads classified (Kraken2, public rumen DB)
f <- src("Fig2F_classification.tsv"); f[, type := factor(type, levels = c("CEMG", "RF"))]
pF <- ggplot(f, aes(type, mean_pct_classified, fill = type)) + geom_col(width = 0.55, alpha = FILL_A) +
  geom_text(aes(label = sprintf("%.0f%%", mean_pct_classified)), vjust = -0.4, fontface = "bold", size = 3, family = "Helvetica") +
  scale_fill_manual(values = COL, guide = "none") + scale_y_continuous(limits = c(0, 70), expand = expansion(mult = c(0, 0))) +
  labs(x = NULL, y = "Reads classified vs public\nrumen catalogues (%)")
## Tag placement: every tag is positioned inside its own plot area (no tag margin),
## so every tag sits at the left edge of its column, aligned with that panel's y-axis title, and the visible gaps
## between columns are equal (TX/TX_CF = horizontal tag offset; MB = optional extra left pad for column 2).
tagpos <- function(x) theme(plot.tag.location = "plot", plot.tag.position = c(x, 1),
                            plot.tag = element_text(size = 16, face = "plain", hjust = 0, vjust = 1),
                            legend.box.margin = margin(t = 16), plot.margin = margin(5.5, 5.5, 5.5, 5.5))
TX <- 0.0; TX_CF <- 0.0
## one 2 x 3 grid so columns align across rows
MB <- 0
padl <- function(pt) theme(plot.margin = margin(5.5, 5.5, 5.5, 5.5 + pt))
## x-axis titles: per-cow panels "Cow ID"; CEMG-vs-RF panels "Metagenome Type"
XC <- labs(x = "Cow ID"); XA <- labs(x = "Metagenome Type")
XGAP <- theme(axis.title.x = element_text(face = "bold", margin = margin(t = 6)))  # gap between x tick labels and x title (pt)
XC <- list(XC, XGAP); XA <- list(XA, XGAP)
pA <- pA + XA; pB <- pB + XC; pC <- pC + XC; pD <- pD + XC; pE <- pE + XC; pF <- pF + XA
p <- wrap_plots(pA + tagpos(TX), pB + tagpos(TX) + padl(MB), pC + tagpos(TX_CF),
                pD + tagpos(TX), pE + tagpos(TX) + padl(MB), pF + tagpos(TX_CF), ncol = 3) + tagz
save_fig(p, SD, "Fig2", 7.2, 5.5)
cat("A: median CEMG", median(ab$CEMG_cumulative), "RF", median(ab$RF), "CEMG>RF", sum(ab$CEMG_cumulative > ab$RF), "/9; p", wt$p_wilcoxon_exact, "\n")
cat("B: CEMG-only mean", round(mean(ab$CEMG_only),1), "sd", round(sd(ab$CEMG_only),1), "; RF-only mean", round(mean(ab$RF_only),1), "sd", round(sd(ab$RF_only),1), "\n")
for (t in c(0.01, 0.1)) { x <- cd[threshold == t]; cat("species", t, ": CEMG-only mean", round(mean(x$CEMG_only),1), "median", median(x$CEMG_only),
  "; RF-only mean", round(mean(x$RF_only),1), "median", median(x$RF_only), "; shared%", sprintf("%.2f-%.2f", min(100*x$shared/(x$CEMG_only+x$shared+x$RF_only)), max(100*x$shared/(x$CEMG_only+x$shared+x$RF_only))),
  "; totals median CEMG", median(x$CEMG_only + x$shared), "RF", median(x$RF_only + x$shared), "\n") }
cat("E: CEMG-only uSGB % range", range(e[grp == "CEMG-only species", pct]), "median", median(e[grp == "CEMG-only species", pct]), "; RF-only", range(e[grp == "RF-only species", pct]), "median", median(e[grp == "RF-only species", pct]), "\n")
cat("F:", sprintf("%s %.3f", f$type, f$mean_pct_classified), "\n")
