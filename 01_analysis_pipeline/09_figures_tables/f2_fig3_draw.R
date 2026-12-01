Sys.getenv_expand <- function(s) { for (v in regmatches(s, gregexpr("\\$\\{[A-Z_]+\\}", s))[[1]]) s <- sub(v, Sys.getenv(gsub("[${}]", "", v)), s, fixed = TRUE); s }
## Fig 3 drawn from tables/F2_Fig3{A,B,C}_values.tsv (f2_fig3_tables.py).
source(file.path(path.expand(path.expand(Sys.getenv_expand("${ANALYSIS_DIR}/Revision_2026-11-18/scripts"))), "fig_common_v15.R"))
A <- fread(file.path(TB, "F2_Fig3A_values.tsv")); B <- fread(file.path(TB, "F2_Fig3B_values.tsv")); C <- fread(file.path(TB, "F2_Fig3C_values.tsv"))
stopifnot(nrow(A) == 6, nrow(B) == 19, nrow(C) == 4, all(A$version == "relabelled"), A[k == 3, insample_panel] == "CBA+M9_inulin+RM02")
stopifnot(identical(round(C$mean, 1), c(78.4, 86.7, 53.1, 88.3)))
CV <- c("Cross-validated\n(leave-one-cow-out)" = COL[["CEMG"]], "In-sample best" = COL[["RF"]])
CB <- c("Add media\n(within a cow)" = COL[["CEMG"]], "Add cows\n(3-media panel)" = COL[["RF"]])
legin <- theme(legend.position = c(0.97, 0.04), legend.justification = c(1, 0), legend.background = element_blank(), legend.key.height = unit(0.62, "cm"))
d <- rbind(A[, .(k, y = loco_mean, sd = loco_sd, s = names(CV)[1])], A[, .(k, y = insample, sd = NA_real_, s = names(CV)[2])])
d[, s := factor(s, levels = names(CV))]
pA <- ggplot(d, aes(k, y, colour = s)) +
  geom_vline(xintercept = 3, linetype = "dashed", colour = "grey70") +
  annotate("text", x = 3.1, y = 52, label = "3 media:\nCBA + M9 (inulin) + RM02", hjust = 0, colour = "grey55", size = 2.6, lineheight = 0.9) +
  geom_errorbar(aes(ymin = y - sd, ymax = y + sd), width = 0.12, linewidth = 0.6, na.rm = TRUE) +
  geom_line(linewidth = 0.9) + geom_point(size = 2.4, alpha = 0.8) +
  scale_colour_manual(values = CV) + scale_x_continuous(breaks = 1:6) + scale_y_continuous(limits = c(0, 102), breaks = seq(0, 100, 25)) +
  labs(x = "Media in panel (k)", y = "% Genus diversity captured") + th + legin
B[, s := factor(ifelse(curve == "add_media", names(CB)[1], names(CB)[2]), levels = names(CB))]
stopifnot(nrow(B[curve == "add_cows"]) == 9, nrow(B[curve == "add_media"]) == 10)
pB <- ggplot(B, aes(x, value, colour = s)) + geom_line(linewidth = 0.9) + geom_point(size = 2.4, alpha = 0.8) +
  scale_colour_manual(values = CB) + scale_x_continuous(breaks = 1:10) +
  labs(x = "Number of media\n(or number of cows)", y = "Cumulative genus recovery (%)") + th + legin
lv <- c("Richness-optimal (CBA + M9-inulin + RM02)", "Rumen-optimal (CBA + M9-cellulose)")
C[, lab := factor(panel, levels = lv, labels = c("Richness-optimal\n(CBA + M9-inulin +\nRM02)", "Rumen-optimal\n(CBA + M9-cellulose)"))]
C[, measure := factor(measure, levels = c("Total genus richness (%)", "Selected rumen genera in RF (%)"))]
pC <- ggplot(C, aes(lab, mean, fill = measure)) +
  geom_col(position = position_dodge(0.8), width = 0.75, alpha = FILL_A) +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), position = position_dodge(0.8), width = 0.15, linewidth = 0.5) +
  geom_text(aes(y = mean + sd, label = sprintf("%.0f", mean)), position = position_dodge(0.8), vjust = -0.5, size = 2.6) +
  scale_fill_manual(values = setNames(c(COL[["CEMG"]], COL[["RF"]]), levels(C$measure))) +
  scale_y_continuous(limits = c(0, 104), breaks = seq(0, 100, 25), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Genus richness (%)") + th + theme(axis.text.x = element_text(size = 6.5), legend.direction = "vertical")
p <- (pA | pB | pC) + plot_layout(widths = c(1, 1, 0.95)) + tagz
save3(p, "Fig3_v15", 9.4, 3.3, 300)
