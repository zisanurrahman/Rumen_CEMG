Sys.getenv_expand <- function(s) { for (v in regmatches(s, gregexpr("\\$\\{[A-Z_]+\\}", s))[[1]]) s <- sub(v, Sys.getenv(gsub("[${}]", "", v)), s, fixed = TRUE); s }
## Fig 4 drawn from tables (A-C on the MAG basis; D: phylum composition of the 412 genomes).
source(file.path(path.expand(path.expand(Sys.getenv_expand("${ANALYSIS_DIR}/Revision_2026-11-18/scripts"))), "fig_common_v15.R"))
b <- fread(file.path(TB, "G1_checkm2_bins_both_arms.tsv")); pc <- fread(file.path(TB, "G1_percow_recovery.tsv")); ph <- fread(file.path(TB, "G1_fig4D_phyla.tsv"))
m <- b[is_MAG_50_10 == 1]; stopifnot(nrow(b) == 898, nrow(m[arm == "CEMG"]) == 721, nrow(m[arm == "RF"]) == 51, sum(ph$n) == 412)
m[, arm := factor(arm, levels = c("CEMG", "RF"))]
pA <- ggplot(m, aes(completeness, contamination, colour = arm)) +
  geom_point(size = 1.3, alpha = 0.6) + scale_colour_manual(values = COL, labels = c(sprintf("CEMG (n = %d)", sum(m$arm == "CEMG")), sprintf("RF (n = %d)", sum(m$arm == "RF")))) +
  geom_vline(xintercept = 90, linetype = "dashed", colour = "grey60") + geom_hline(yintercept = 5, linetype = "dashed", colour = "grey60") +
  scale_x_continuous(limits = c(50, 100)) + scale_y_continuous(limits = c(0, 10)) + labs(x = "Completeness (%)", y = "Contamination (%)") + th
q <- m[, .(HQ = 100 * mean(is_HQ_90_5), NC = 100 * mean(is_NC_95_5), n = .N), by = arm]
ql <- melt(q, id.vars = c("arm", "n"), variable.name = "tier", value.name = "pct")
ql[, tier := factor(tier, levels = c("HQ", "NC"), labels = c("High quality\n(>= 90%, <= 5%)", "Near-complete\n(>= 95%, <= 5%)"))]
pB <- ggplot(ql, aes(tier, pct, fill = arm)) + geom_col(position = position_dodge(0.8), width = 0.75, alpha = FILL_A) +
  geom_text(aes(label = sprintf("%.1f", pct)), position = position_dodge(0.8), vjust = -0.4, size = 2.5) +
  scale_fill_manual(values = COL) + scale_y_continuous(limits = c(0, 70), expand = expansion(mult = c(0, 0.02))) + labs(x = NULL, y = "MAGs (%)") + th
pc[, arm := factor(arm, levels = c("CEMG", "RF"))]
pC <- ggplot(pc, aes(assembly_read_pairs_M, MAGs, colour = arm)) + geom_point(size = 2.4, alpha = 0.85) +
  ggrepel::geom_text_repel(aes(label = cow), size = 2.1, seed = 1, min.segment.length = 0, box.padding = 0.25, max.overlaps = Inf, show.legend = FALSE) +
  scale_colour_manual(values = COL) + scale_y_continuous(limits = c(0, 105), expand = expansion(mult = c(0.02, 0.02))) +
  labs(x = "Read pairs entering the assembly (M)", y = "MAGs per cow (>= 50%, <= 10%)") + th
ph[, phylum := factor(phylum, levels = ph[order(-n), phylum])]
pD <- ggplot(ph, aes(phylum, n)) + geom_col(fill = "#666666", alpha = FILL_A, width = 0.75) + geom_text(aes(label = n), vjust = -0.4, size = 2.5) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) + labs(x = NULL, y = "Genomes (n = 412)") + th + theme(axis.text.x = element_text(angle = 40, hjust = 1))
p <- (pA | pB) / (pC | pD) + tagz
save3(p, "Fig4_v15", 7.5, 6.6, 300)
