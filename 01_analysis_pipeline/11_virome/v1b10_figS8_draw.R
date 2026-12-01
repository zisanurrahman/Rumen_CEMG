Sys.getenv_expand <- function(s) { for (v in regmatches(s, gregexpr("\\$\\{[A-Z_]+\\}", s))[[1]]) s <- sub(v, Sys.getenv(gsub("[${}]", "", v)), s, fixed = TRUE); s }
## Fig. S8: caller sensitivity of Fig 7A/7B/7D (geNomad, VS2, union) plus call quality.
## Drawn only from tables written by v1b9_sensitivity_tables.py and v1b8_call_quality.py. Fig 7 itself stays geNomad-only.
source(file.path(path.expand(path.expand(Sys.getenv_expand("${ANALYSIS_DIR}/Revision_2026-11-18/scripts"))), "fig_common_v15.R"))
SETL <- c(genomad = "geNomad", vs2 = "VirSorter2", union = "geNomad +\nVirSorter2")
A <- fread(file.path(TB, "V1b_FigSX_tags.tsv")); stopifnot(nrow(A) == 9)
A[, cls := factor(c("CEMG-only" = "CEMG", shared = "Shared", "RF-only" = "RF")[class], levels = c("CEMG", "Shared", "RF"))]
A[, setl := factor(SETL[set], levels = SETL)]
At <- A[, .(n = sum(n_vOTUs)), by = setl]
pA <- ggplot(A, aes(setl, n_vOTUs, fill = cls)) + geom_col(width = 0.65, alpha = FILL_A, position = position_stack(reverse = TRUE)) +
  geom_text(data = A[cls != "Shared"], aes(label = sprintf("%s\n(%.1f%%)", format(n_vOTUs, big.mark = ","), pct)), position = position_stack(vjust = 0.5, reverse = TRUE), size = 2.1) +
  geom_text(data = At, aes(setl, n, label = format(n, big.mark = ",")), inherit.aes = FALSE, vjust = -0.4, size = 2.3) +
  scale_fill_manual(values = COL, labels = c(CEMG = "CEMG-only", Shared = "shared", RF = "RF-only")) +
  scale_y_continuous(labels = function(x) format(x, big.mark = ","), expand = expansion(mult = c(0, 0.08))) +
  labs(x = NULL, y = "vOTUs (pooled catalogue)") + th
P <- fread(file.path(TB, "V1b_FigSX_paired.tsv"), colClasses = list(numeric = c("CEMG", "RF"))); S <- fread(file.path(TB, "V1b_FigSX_stats.tsv")); stopifnot(nrow(P) == 54, nrow(S) == 6)
pp <- function(pnl, ylab) {
  d <- melt(P[panel == pnl], id.vars = c("set", "cow"), measure.vars = c("CEMG", "RF"), variable.name = "grp", value.name = "n")
  d[, setl := factor(SETL[set], levels = SETL)]
  md <- d[, .(n = median(n)), by = .(setl, grp)]
  s <- S[panel == pnl][, setl := factor(SETL[set], levels = SETL)]
  s[, lab := sprintf("%s\nCEMG > RF %s", pfmt(exact_p), CEMG_gt_RF_cows)]
  ggplot(d, aes(grp, n)) + geom_line(aes(group = cow), colour = "grey65", linewidth = 0.5) +
    geom_line(data = md, aes(group = 1), linetype = "dashed", linewidth = 0.9) +
    geom_point(aes(fill = grp), shape = 21, colour = "white", size = 2, alpha = 0.85) +
    geom_text(data = s, aes(x = 1.5, y = Inf, label = lab), vjust = 1.3, size = 2.2, fontface = "italic", colour = "grey35", inherit.aes = FALSE) +
    facet_wrap(~setl, nrow = 1, scales = "free_y") + scale_fill_manual(values = COL, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0.06, 0.32))) + labs(x = NULL, y = ylab) + th
}
pB <- pp("B", "Cumulative vOTU richness per cow")
pD <- pp("D", "vOTU richness at 3 M read pairs\n(CEMG: median per plate)")
Q <- fread(file.path(TB, "caller_call_quality.tsv"))
qm <- c(pct_zero_viral_genes = "0 viral\ngenes", pct_host_gt_viral_genes = "host genes >\nviral genes", pct_ge_medium = ">= medium\nquality")
Qd <- Q[metric %in% names(qm) & class != "vOTU_level"][, value := as.numeric(value)]
stopifnot(nrow(Qd) == 18)
Qd[, met := factor(qm[metric], levels = qm)]
Qd[, cl := factor(c(genomad_only = "geNomad only", both = "both", vs2_only = "VirSorter2 only")[class], levels = c("geNomad only", "both", "VirSorter2 only"))]
pQ <- ggplot(Qd, aes(met, value, fill = cl)) + geom_col(position = position_dodge(0.8), width = 0.75, alpha = FILL_A) +
  geom_text(aes(label = ifelse(value < 10, sprintf("%.1f", value), sprintf("%.0f", value))), position = position_dodge(0.8), vjust = -0.3, size = 2) +
  facet_wrap(~arm, nrow = 1) + scale_fill_manual(values = c("geNomad only" = "#1B9E77", both = "#666666", "VirSorter2 only" = "#7570B3")) +
  scale_y_continuous(limits = c(0, 105), expand = expansion(mult = c(0, 0))) +
  labs(x = NULL, y = "Contigs (%, CheckV on full contigs)") + th + theme(axis.text.x = element_text(size = 6.5))
p <- (pA | pB) / (pD | pQ) + plot_layout(widths = c(1, 2)) + tagz
save3(p, "FigSX_caller_sensitivity_v15", 10, 6.6, 600)
