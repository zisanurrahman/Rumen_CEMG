# =============================================================================
# Fig. 7: CEMG and direct metagenomes capture distinct fractions of the rumen virome.
# values from ../source_data (
# written by v1g_fig7_tables.py; drawing logic from v1g_fig7_draw.R):
#   A-D, F: harmonised catalogue (geNomad on both arms), 24,053 vOTUs
#   E: extended CEMG catalogue (geNomad + VirSorter2) host links
# Run: Rscript Fig7.R   (paths resolve relative to this file)
# =============================================================================
args <- commandArgs(trailingOnly = FALSE)
HERE <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
FIGDIR <- dirname(HERE); ROOT <- dirname(FIGDIR); SD <- file.path(FIGDIR, "source_data")
source(file.path(ROOT, "_common", "theme.R"))
rd <- function(f) fread(file.path(SD, f))
big <- function(x) format(x, big.mark = ",", trim = TRUE)

st <- rd("Fig7_stats.tsv"); gs <- function(p, k) st[panel == p & statistic == k, value]

# ---- A: catalogue composition ------------------------------------------------
A <- rd("Fig7A_values.tsv")
A[, cls := factor(c("CEMG-only" = "CEMG", shared = "Shared", "RF-only" = "RF")[class], levels = c("CEMG", "Shared", "RF"))]
tot <- sum(A$n_vOTUs); stopifnot(tot == 24053, A[class == "shared", n_vOTUs] == 48)
pA <- ggplot(A, aes(x = 1, y = n_vOTUs, fill = cls)) +
  geom_col(width = 0.75, alpha = FILL_A, position = position_stack(reverse = TRUE)) +
  geom_text(data = A[cls != "Shared"], aes(label = sprintf("%s\n%s (%.1f%%)", class, big(n_vOTUs), pct)),
            position = position_stack(vjust = 0.5, reverse = TRUE), size = 3.1) +
  annotate("text", x = 1.42, y = A[cls == "CEMG", n_vOTUs], label = sprintf("shared %d\n(%.1f%%)", A[cls == "Shared", n_vOTUs], A[cls == "Shared", pct]),
           hjust = 0, size = 3.0) +
  scale_fill_manual(values = COL) + scale_x_continuous(limits = c(0.55, 1.85)) +
  scale_y_continuous(labels = big, expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = sprintf("vOTUs (combined catalog,\nn = %s)", big(tot))) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "none")

# ---- B, D: paired per-cow richness -------------------------------------------
BD <- rd("Fig7BD_values.tsv")
ptxt <- function(p) sprintf("Wilcoxon signed-rank %s", pfmt(as.numeric(gs(p, "exact_two_sided_p"))))   # exact, two-sided, paired by cow (n = 9)
pB <- paired_plot(BD[, .(cow, CEMG = cemg_cumulative_full, RF = rf_full)], "Cumulative vOTU richness\nper cow", ptxt("B")) + labs(x = "Metagenome Type") +
  scale_y_continuous(labels = big, expand = expansion(mult = c(0.06, 0.18)))
pD <- paired_plot(BD[, .(cow, CEMG = cemg_median_per_plate_3M, RF = rf_3M)], "vOTU richness at\n3 M read pairs", ptxt("D")) + labs(x = "Metagenome Type") +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.18))) +
  scale_x_discrete(labels = c(CEMG = "CEMG", RF = "RF"))

# ---- C: CEMG viral vs bacterial genus richness --------------------------------
C <- rd("Fig7C_values.tsv")
ct <- cor.test(C$cemg_genus_cumulative, C$cemg_vOTU_cumulative)
stopifnot(abs(ct$estimate - as.numeric(gs("C", "pearson_r_CEMG"))) < 1e-3, abs(ct$p.value - as.numeric(gs("C", "pearson_p_CEMG"))) < 1e-3)
pC <- ggplot(C, aes(cemg_genus_cumulative, cemg_vOTU_cumulative)) +
  geom_smooth(method = "lm", formula = y ~ x, colour = COL[["CEMG"]], fill = COL[["CEMG"]], alpha = 0.15, linewidth = 0.7) +
  geom_point(shape = 21, fill = COL[["CEMG"]], colour = "white", size = 2.4, alpha = 0.85) +
  ggrepel::geom_text_repel(aes(label = cow), size = 2.9, seed = 1, family = "Helvetica") +
  annotate("text", x = -Inf, y = Inf, hjust = -0.08, vjust = 1.5, size = 3.0, fontface = "italic", colour = "grey35",
           label = sprintf("Pearson r = %.2f, p = %.2f (n = 9)", ct$estimate, ct$p.value)) +
  scale_y_continuous(labels = big, expand = expansion(mult = c(0.06, 0.16))) +
  labs(x = "CEMG genus richness (≥0.1%)", y = "Cumulative CEMG\nvOTU richness")

# ---- E: host links ------------------------------------------------------------
E <- rd("Fig7E_values.tsv")
stopifnot(sum(E[evidence != "iPHoP", n_vOTUs]) == 413, sum(E[evidence != "iPHoP" & grepl("412", host_kind), n_vOTUs]) == 277)
EV <- c(CRISPR = "Direct: CRISPR spacer\nmatch to host genome\nor contig", prophage = "Direct: prophage in\nhost genome or contig",
        iPHoP = "Predicted: iPHoP\n(genus, score ≥ 90)")
E[, ev := factor(EV[evidence], levels = rev(EV))]
HK <- c("host genome (412 representatives)", "unbinned or other contig", "provirus contig", "genus-level prediction (score >= 90)")
E[, hk := factor(host_kind, levels = HK)]
pE <- ggplot(E, aes(n_vOTUs, ev, fill = hk)) +
  geom_col(width = 0.75, alpha = FILL_A, position = position_dodge2(preserve = "single", reverse = TRUE)) +
  scale_fill_manual(values = setNames(c("#1B9E77", "#7570B3", "#E7298A", "#666666"), HK),
                    labels = c("412 genomes", "Unbinned or other contig", "Provirus contig", "iPHoP genus call")) +
  scale_x_log10(limits = c(1, 1e5), breaks = 10^(0:4), labels = scales::trans_format("log10", scales::math_format(10^.x)), expand = expansion(mult = c(0, 0))) +
  guides(fill = guide_legend(nrow = 2)) +
  labs(x = "vOTUs", y = NULL) +
  theme(axis.text.y = element_text(size = 8.5, lineheight = 0.9))

# ---- F: lifestyles --------------------------------------------------------------
Fv <- rd("Fig7F_values.tsv")
Fl <- melt(Fv, id.vars = c("arm", "n"), measure.vars = c("pct_temperate", "pct_virulent"), variable.name = "life", value.name = "pct")
Fl[, life := factor(c(pct_temperate = "temperate", pct_virulent = "virulent")[as.character(life)], levels = c("virulent", "temperate"))]
pF <- ggplot(Fl, aes(sprintf("%s\n(n = %d)", arm, n), pct, fill = life)) +
  geom_col(width = 0.65, alpha = FILL_A) +
  geom_text(aes(label = sprintf("%.1f%%", pct)), position = position_stack(vjust = 0.5), size = 3.1) +
  scale_fill_manual(values = c(temperate = "#7570B3", virulent = "#E6AB02"), labels = c(temperate = "Temperate", virulent = "Virulent")) +
  scale_y_continuous(limits = c(0, 100.01), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Metagenome Type", y = "vOTUs ≥ medium quality (%)")

## larger text (as Figs 4-6), two-column layout at 7.2 in page width
TS_TITLE <- 10.5; TS_TEXT <- 9; TS_LEG <- 9
big_txt <- theme(axis.title = element_text(size = TS_TITLE, face = "bold"),
                 axis.title.x = element_text(size = TS_TITLE, face = "bold", margin = margin(t = 4)),
                 axis.text = element_text(size = TS_TEXT, colour = "black"),
                 legend.text = element_text(size = TS_LEG), legend.key.size = unit(9, "pt"),
                 plot.margin = margin(4, 6, 4, 4))
pA <- pA + big_txt + theme(axis.title.y = element_text(size = TS_TITLE, face = "bold", margin = margin(r = 8))); pB <- pB + big_txt; pC <- pC + big_txt; pD <- pD + big_txt
pE <- pE + big_txt + theme(axis.text.y = element_text(size = 8.5, lineheight = 0.9, colour = "black"),
                           legend.location = "plot", legend.justification = "left",
                           legend.box.margin = margin(t = 4, l = 40))   # clear of both the E and F tags
pF <- pF + big_txt
## enlarge the Wilcoxon annotation drawn by paired_plot() (shared helper uses 2.7 mm)
for (q in c("pB", "pD")) { g <- get(q); for (i in seq_along(g$layers)) if (inherits(g$layers[[i]]$geom, "GeomText")) g$layers[[i]]$aes_params$size <- 3.0; assign(q, g) }
## E has long row labels: free its left side so A and C keep their own y-axis alignment
p <- wrap_plots(pA, pB, free(pC, type = "label", side = "b"), pD,
                free(free(pE, type = "panel", side = "l"), type = "label", side = "b"),
                free(pF, type = "label", side = "l"), ncol = 2) + tagz   # F y title sits next to its own (short) tick labels
save_fig(p, FIGDIR, "Fig7", 7.2, 9.2)
