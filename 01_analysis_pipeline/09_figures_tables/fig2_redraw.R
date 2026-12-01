Sys.getenv_expand <- function(s) { for (v in regmatches(s, gregexpr("\\$\\{[A-Z_]+\\}", s))[[1]]) s <- sub(v, Sys.getenv(gsub("[${}]", "", v)), s, fixed = TRUE); s }
## Fig. 2 with panels A and B at >= 0.1%, GTDB-relabelled genus counts (public rumen Kraken2 DB).
## Panels C-F from their existing inputs (fig2_unchanged_inputs.py). 7.2 x 5.5 in, 600 dpi.
source(file.path(path.expand(path.expand(Sys.getenv_expand("${ANALYSIS_DIR}/Revision_2026-10-21/scripts"))), "fig_common.R"))
ab <- fread(file.path(TB, "T1_Fig2AB_values.tsv"))
stopifnot(nrow(ab) == 9, median(ab$CEMG_cumulative) == 71, median(ab$RF) == 42)
## exact two-sided paired Wilcoxon P by full sign enumeration (t2b_exact_wilcoxon.py); R wilcox.test and scipy 1.x drop to a normal approximation with ties
wt <- fread(file.path(TB, "T2_FigS3_wilcoxon_exact.tsv")); w <- list(p.value = wt[level == "genus" & labelling == "relabelled" & threshold == 0.1, p_wilcoxon_exact])
stopifnot(length(w$p.value) == 1, round(w$p.value, 4) == 0.0039)
pA <- paired_plot(data.table(cow = ab$cow, CEMG = ab$CEMG_cumulative, RF = ab$RF), "Genera detected (≥0.1%)",
                  paste0("paired Wilcoxon ", pfmt(w$p.value)))
pB <- stack_plot(ab[, .(cow, CEMG_only, shared, RF_only)], "Genera (≥0.1%, Kraken2)")
cd <- fread(file.path(TB, "Fig2CD_mpa_species_2x2.tsv"))
pC <- stack_plot(cd[threshold == 0.01, .(cow, CEMG_only, shared, RF_only)], "Species (≥0.01%, MetaPhlAn4)")
pD <- stack_plot(cd[threshold == 0.1,  .(cow, CEMG_only, shared, RF_only)], "Species (≥0.1%, MetaPhlAn4)")
e <- melt(fread(file.path(TB, "Fig2E_uncharacterized_pct.tsv")), id.vars = "cow", variable.name = "grp", value.name = "pct")
e[, grp := factor(ifelse(grp == "CEMG_only_pct", "CEMG-only species", "RF-only species"), levels = c("CEMG-only species", "RF-only species"))]
pE <- ggplot(e, aes(cow, pct, fill = grp)) + geom_col(position = position_dodge(width = 0.8), width = 0.75, alpha = FILL_A) +
  scale_fill_manual(values = c("CEMG-only species" = COL[["CEMG"]], "RF-only species" = COL[["RF"]])) +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.02))) + labs(x = NULL, y = "Uncharacterized species (%)") + th
f <- fread(file.path(TB, "Fig2F_classification.tsv")); f[, type := factor(type, levels = c("CEMG", "RF"))]
pF <- ggplot(f, aes(type, mean_pct_classified, fill = type)) + geom_col(width = 0.55, alpha = FILL_A) +
  geom_text(aes(label = sprintf("%.0f%%", mean_pct_classified)), vjust = -0.4, fontface = "bold", size = 3) +
  scale_fill_manual(values = COL, guide = "none") + scale_y_continuous(limits = c(0, 70), expand = expansion(mult = c(0, 0))) +
  labs(x = NULL, y = "Reads classified vs public\nrumen catalogues (%)") + th
p <- (pA | pB | pC) / (pD | pE | pF) + tagz
save3(p, "Fig2_revised_genus_ge0.1pct_relabelled", 7.2, 5.5, 600)
