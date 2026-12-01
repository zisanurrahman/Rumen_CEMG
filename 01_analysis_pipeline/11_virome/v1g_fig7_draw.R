Sys.getenv_expand <- function(s) { for (v in regmatches(s, gregexpr("\\$\\{[A-Z_]+\\}", s))[[1]]) s <- sub(v, Sys.getenv(gsub("[${}]", "", v)), s, fixed = TRUE); s }
## Fig 7 (virome), drawn only from the tables written by v1g_fig7_tables.py. Panels A-D and F: harmonised catalogue
## (geNomad calls on both arms). Panel E: extended CEMG catalogue (geNomad + VirSorter2), host links.
source(file.path(path.expand(path.expand(Sys.getenv_expand("${ANALYSIS_DIR}/Revision_2026-11-18/scripts"))), "fig_common_v15.R"))
st <- fread(file.path(TB, "V1_Fig7_stats.tsv")); gs <- function(p, k) st[panel == p & statistic == k, value]
A <- fread(file.path(TB, "V1_Fig7A_values.tsv")); A[, cls := factor(c("CEMG-only" = "CEMG", shared = "Shared", "RF-only" = "RF")[class], levels = c("CEMG", "Shared", "RF"))]
tot <- sum(A$n_vOTUs)
pA <- ggplot(A, aes(x = 1, y = n_vOTUs, fill = cls)) + geom_col(width = 0.6, alpha = FILL_A, position = position_stack(reverse = TRUE)) +
  geom_text(data = A[cls != "Shared"], aes(label = sprintf("%s\n%s (%.1f%%)", class, format(n_vOTUs, big.mark = ","), pct)), position = position_stack(vjust = 0.5, reverse = TRUE), size = 2.5) +
  annotate("text", x = 1.42, y = A[cls == "CEMG", n_vOTUs], label = sprintf("shared %d (%.1f%%)", A[cls == "Shared", n_vOTUs], A[cls == "Shared", pct]), hjust = 0, size = 2.4) +
  scale_fill_manual(values = COL) + scale_x_continuous(limits = c(0.6, 2.1)) + scale_y_continuous(labels = function(x) format(x, big.mark = ","), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = sprintf("vOTUs (harmonised catalogue, n = %s)", format(tot, big.mark = ","))) + th + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "none")
BD <- fread(file.path(TB, "V1_Fig7BD_values.tsv"))
pB <- paired_plot(BD[, .(cow, CEMG = cemg_cumulative_full, RF = rf_full)], "Cumulative vOTU richness per cow",
  sprintf("exact two-sided Wilcoxon %s\nCEMG > RF in %s/9 cows", pfmt(as.numeric(gs("B", "exact_two_sided_p"))), gs("B", "CEMG_gt_RF_cows"))) +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.30)))
pD <- paired_plot(BD[, .(cow, CEMG = cemg_median_per_plate_3M, RF = rf_3M)], "vOTU richness at 3 M read pairs",
  sprintf("exact two-sided Wilcoxon %s\nCEMG > RF in %s/9 cows", pfmt(as.numeric(gs("D", "exact_two_sided_p"))), gs("D", "CEMG_gt_RF_cows"))) +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.30))) +
  scale_x_discrete(labels = c(CEMG = "CEMG\n(median per plate)", RF = "RF"))
C <- fread(file.path(TB, "V1_Fig7C_values.tsv"))
pC <- ggplot(C, aes(cemg_genus_cumulative, cemg_vOTU_cumulative)) + geom_smooth(method = "lm", formula = y ~ x, colour = COL[["CEMG"]], fill = COL[["CEMG"]], alpha = 0.15, linewidth = 0.7) +
  geom_point(shape = 21, fill = COL[["CEMG"]], colour = "white", size = 2.4, alpha = 0.85) + ggrepel::geom_text_repel(aes(label = cow), size = 2.1, seed = 1) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.08, vjust = 1.5, size = 2.7, fontface = "italic", colour = "grey35",
           label = sprintf("Pearson r = %.2f, p = %.2f (n = 9)", as.numeric(gs("C", "pearson_r_CEMG")), as.numeric(gs("C", "pearson_p_CEMG")))) +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.16))) +
  labs(x = "CEMG genus richness (GTDB, >= 0.1%)", y = "Cumulative CEMG vOTU richness") + th
E <- fread(file.path(TB, "V1_Fig7E_values.tsv"))
E[, ev := factor(c(CRISPR = "Direct: CRISPR spacer\nmatch to host genome\nor contig", prophage = "Direct: prophage in\nhost genome or contig", iPHoP = "Predicted: iPHoP\n(genus, score >= 90)")[evidence],
                 levels = rev(c("Direct: CRISPR spacer\nmatch to host genome\nor contig", "Direct: prophage in\nhost genome or contig", "Predicted: iPHoP\n(genus, score >= 90)")))]
E[, hk := factor(host_kind, levels = c("host genome (412 representatives)", "unbinned or other contig", "provirus contig", "genus-level prediction (score >= 90)"))]
## one bar per evidence x host kind (dodged, not stacked: stacking is not additive on a log axis)
pE <- ggplot(E, aes(n_vOTUs, ev, fill = hk)) + geom_col(width = 0.75, alpha = FILL_A, position = position_dodge2(preserve = "single", reverse = TRUE)) +
  geom_text(aes(label = format(n_vOTUs, big.mark = ",")), position = position_dodge2(width = 0.75, preserve = "single", reverse = TRUE), hjust = -0.15, size = 2.3) +
  scale_fill_manual(values = c("host genome (412 representatives)" = "#1B9E77", "unbinned or other contig" = "#7570B3", "provirus contig" = "#E7298A", "genus-level prediction (score >= 90)" = "#666666"),
                    labels = c("412 genomes", "unbinned or other contig", "provirus contig", "iPHoP genus call")) +
  scale_x_log10(limits = c(1, 1e5), breaks = 10^(0:4), labels = c("1", "10", "100", "1,000", "10,000"), expand = expansion(mult = c(0, 0))) +
  labs(x = "vOTUs with a host call (log scale)", y = NULL) + th + theme(legend.position = "top", legend.text = element_text(size = 6.5)) + guides(fill = guide_legend(nrow = 2))
Fv <- fread(file.path(TB, "V1_Fig7F_values.tsv"))
Fl <- melt(Fv, id.vars = c("arm", "n"), measure.vars = c("pct_temperate", "pct_virulent"), variable.name = "life", value.name = "pct")
Fl[, life := factor(c(pct_temperate = "temperate", pct_virulent = "virulent")[as.character(life)], levels = c("virulent", "temperate"))]
pF <- ggplot(Fl, aes(sprintf("%s\n(n = %d)", arm, n), pct, fill = life)) + geom_col(width = 0.65, alpha = FILL_A) +
  geom_text(aes(label = sprintf("%.1f%%", pct)), position = position_stack(vjust = 0.5), size = 2.5) +
  scale_fill_manual(values = c(temperate = "#7570B3", virulent = "#E6AB02")) + scale_y_continuous(limits = c(0, 100.01), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "vOTUs >= medium quality (%)") + th
p <- (pA | pB | pC) / (pD | pE | pF) + tagz
save3(p, "Fig7_v15", 9.5, 6.4, 600)
