Sys.getenv_expand <- function(s) { for (v in regmatches(s, gregexpr("\\$\\{[A-Z_]+\\}", s))[[1]]) s <- sub(v, Sys.getenv(gsub("[${}]", "", v)), s, fixed = TRUE); s }
## Fig. 3 from the media-panel analysis (t6_fig3_analysis.py).
## Merged DB (kraken2_custom + PlusPFP), genus >= 0.01% of genus reads, FAA_b averaged with FAA (10 media), sample SD (n - 1).
## 1) Fig 3A/3B with the published (NCBI genus) labelling, cows curve with 9 points.
## 2) Fig 3A/3B/3C with GTDB-relabelled genera; panel C rumen-associated = GTDB genera of the kraken2_public_rumen genomes.
source(file.path(path.expand(path.expand(Sys.getenv_expand("${ANALYSIS_DIR}/Revision_2026-10-21/scripts"))), "fig_common.R"))
A <- fread(file.path(TB, "T6_Fig3A_values.tsv")); B <- fread(file.path(TB, "T6_Fig3B_values.tsv")); C <- fread(file.path(TB, "T6_Fig3C_values.tsv"))
stopifnot(nrow(A) == 12, nrow(B) == 2 * 19, nrow(C) == 6)
stopifnot(all(A[k == 3, insample_panel] == "CBA+M9_inulin+RM02"))
CV <- c("Cross-validated\n(leave-one-cow-out)" = COL[["CEMG"]], "In-sample best" = COL[["RF"]])
CB <- c("Add media\n(within a cow)" = COL[["CEMG"]], "Add cows\n(3-media panel)" = COL[["RF"]])
legin <- theme(legend.position = c(0.97, 0.04), legend.justification = c(1, 0), legend.background = element_blank(), legend.key.height = unit(0.62, "cm"))
panelA <- function(v) {
  a <- A[version == v]
  d <- rbind(a[, .(k, y = loco_mean, sd = loco_sd, s = names(CV)[1])], a[, .(k, y = insample, sd = NA_real_, s = names(CV)[2])])
  d[, s := factor(s, levels = names(CV))]
  ggplot(d, aes(k, y, colour = s)) +
    geom_vline(xintercept = 3, linetype = "dashed", colour = "grey70") +
    annotate("text", x = 3.1, y = 52, label = "3 media:\nCBA + M9 (inulin) + RM02", hjust = 0, colour = "grey55", size = 2.6, lineheight = 0.9) +
    geom_errorbar(aes(ymin = y - sd, ymax = y + sd), width = 0.12, linewidth = 0.6, na.rm = TRUE) +
    geom_line(linewidth = 0.9) + geom_point(size = 2.4, alpha = 0.8) +
    scale_colour_manual(values = CV) + scale_x_continuous(breaks = 1:6) + scale_y_continuous(limits = c(0, 102), breaks = seq(0, 100, 25)) +
    labs(x = "Media in panel (k)", y = "% Genus diversity captured") + th + legin
}
panelB <- function(v) {
  b <- B[version == v]
  b[, s := factor(ifelse(curve == "add_media", names(CB)[1], names(CB)[2]), levels = names(CB))]
  stopifnot(nrow(b[curve == "add_cows"]) == 9, nrow(b[curve == "add_media"]) == 10)
  ggplot(b, aes(x, value, colour = s)) + geom_line(linewidth = 0.9) + geom_point(size = 2.4, alpha = 0.8) +
    scale_colour_manual(values = CB) + scale_x_continuous(breaks = 1:10) +
    labs(x = "Number of media\n(or number of cows)", y = "Cumulative genus recovery (%)") + th + legin
}
p1 <- (panelA("published") | panelB("published")) + tagz
save3(p1, "Fig3AB_rebuild_publishedlabelling_ge0.01pct", 6.4, 3.2, 300)

c2 <- C[version == "relabelled" & panel != "all ten media"]
cl <- rbind(c2[, .(panel, m = "Total genus richness (%)", y = total_richness_pct, sd = total_richness_sd)],
            c2[, .(panel, m = "Rumen-associated genera in RF (%)", y = RF_rumen_recovered_pct, sd = RF_rumen_recovered_sd)])
cl[, m := factor(m, levels = c("Total genus richness (%)", "Rumen-associated genera in RF (%)"))]
cl[, lab := factor(ifelse(grepl("^richness", panel), "Richness-optimal\n(CBA + M9-inulin +\nRM02)", "Rumen-optimal\n(CBA + M9-cellulose)"),
                   levels = c("Richness-optimal\n(CBA + M9-inulin +\nRM02)", "Rumen-optimal\n(CBA + M9-cellulose)"))]
pC <- ggplot(cl, aes(lab, y, fill = m)) +
  geom_col(position = position_dodge(0.8), width = 0.75, alpha = FILL_A) +
  geom_errorbar(aes(ymin = y - sd, ymax = y + sd), position = position_dodge(0.8), width = 0.15, linewidth = 0.5) +
  geom_text(aes(y = y + sd, label = sprintf("%.0f", y)), position = position_dodge(0.8), vjust = -0.5, size = 2.6) +
  scale_fill_manual(values = setNames(c(COL[["CEMG"]], COL[["RF"]]), levels(cl$m))) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Genus richness (%)") + th + theme(axis.text.x = element_text(size = 6.5), legend.direction = "vertical")
p2 <- (panelA("relabelled") | panelB("relabelled") | pC) + plot_layout(widths = c(1, 1, 0.95)) + tagz
save3(p2, "Fig3_revised_mergedDB_GTDB_ge0.01pct", 9.4, 3.3, 300)
