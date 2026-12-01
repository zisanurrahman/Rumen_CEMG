## Fig. 3: a minimal media panel captures most of the cultivable rumen diversity. Reads only ../source_data
## (Kraken2 rumen + PlusPFP DB, GTDB-relabelled genera, >= 0.01% of genus-assigned reads, FAA-2 averaged with FAA, ten media).
get_dir <- function() { a <- grep("^--file=", commandArgs(FALSE), value = TRUE); if (length(a)) dirname(normalizePath(sub("^--file=", "", a))) else getwd() }
SD <- normalizePath(file.path(get_dir(), "..")); ROOT <- normalizePath(file.path(SD, ".."))
source(file.path(ROOT, "_common", "theme.R")); src <- function(f) fread(file.path(SD, "source_data", f))
A <- src("Fig3A_values.tsv"); B <- src("Fig3B_values.tsv"); R <- src("Fig3C_values.tsv")
stopifnot(nrow(A) == 6, nrow(B) == 19, all(A$version == "relabelled"), A[k == 3, insample_panel] == "CBA+M9_inulin+RM02")
stopifnot(round(A[k == 3, loco_mean], 1) == 78.4, round(A[k == 3, loco_sd], 1) == 6.2)
CV <- c("Cross-validated\n(leave-one-cow-out)" = COL[["CEMG"]], "In-sample best" = COL[["RF"]])
CB <- c("Add media\n(within a cow)" = COL[["CEMG"]], "Add cows\n(3-media panel)" = COL[["RF"]])
legin <- theme(legend.position = "inside", legend.position.inside = c(0.97, 0.04), legend.justification = c(1, 0),
               legend.background = element_blank(), legend.key.height = unit(0.55, "cm"), legend.text = element_text(size = 7))
## A: genus diversity captured vs panel size (LOCO mean +/- sample SD; in-sample optimum)
d <- rbind(A[, .(k, y = loco_mean, sd = loco_sd, s = names(CV)[1])], A[, .(k, y = insample, sd = NA_real_, s = names(CV)[2])])
d[, s := factor(s, levels = names(CV))]
pA <- ggplot(d, aes(k, y, colour = s)) +
  geom_vline(xintercept = 3, linetype = "dashed", colour = "grey70") +
  annotate("text", x = 3.1, y = 50, label = "3 media:\nCBA + M9-inulin\n+ RM02", hjust = 0, colour = "grey45", size = 2.4, lineheight = 0.9, family = "Helvetica") +
  geom_errorbar(aes(ymin = y - sd, ymax = y + sd), width = 0.12, linewidth = 0.6, na.rm = TRUE) +
  geom_line(linewidth = 0.9) + geom_point(size = 2.2, alpha = 0.8) +
  scale_colour_manual(values = CV) + scale_x_continuous(breaks = 1:6) + scale_y_continuous(limits = c(0, 102), breaks = seq(0, 100, 25)) +
  labs(x = "Media in panel (k)", y = "Genus diversity captured (%)") + legin
## B: cumulative genus recovery adding media (greedy, per cow) or cows (3-media panel)
B[, s := factor(ifelse(curve == "add_media", names(CB)[1], names(CB)[2]), levels = names(CB))]
stopifnot(nrow(B[curve == "add_cows"]) == 9, nrow(B[curve == "add_media"]) == 10)
pB <- ggplot(B, aes(x, value, colour = s)) + geom_line(linewidth = 0.9) + geom_point(size = 2.2, alpha = 0.8) +
  scale_colour_manual(values = CB) + scale_x_continuous(breaks = 1:10) +
  labs(x = "Number of media\n(or number of cows)", y = "Cumulative genus recovery (%)") + legin
## C: recovery of the genera detected in each cow's RF sample, for all RF genera and for the selected rumen genera
##   (a subset of all RF genera). Values from 01_analysis_pipeline/09_figures_tables/Fig3C_rf_norm.py.
stopifnot(nrow(R) == 6, round(R[panel == "All 10 media" & measure == "All genera in RF", mean]) == 28,
          identical(round(R[measure == "Selected rumen genera in RF", mean], 1)[1:2], c(86.7, 88.3)))
PC <- c("CBA + M9-inulin + RM02 (3 media)" = COL[["CEMG"]], "CBA + M9-cellulose (2 media)" = COL[["RF"]], "All 10 media" = COL[["Shared"]])
R[, pan := factor(panel, levels = names(PC))]
ML <- c("All genera in RF" = "All genera\nin RF", "Selected rumen genera in RF" = "Selected rumen\ngenera in RF")
R[, mlab := factor(ML[measure], levels = ML)]
Rc <- R[, .(v = as.numeric(strsplit(per_cow_pct, ";")[[1]])), by = .(pan, mlab)]
dg <- position_dodge(0.85)
pC <- ggplot(R, aes(mlab, mean, fill = pan)) +
  geom_col(position = dg, width = 0.8, alpha = FILL_A) +
  geom_point(data = Rc, aes(mlab, v, group = pan), position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.85, seed = 1),
             size = 0.7, colour = "grey25", alpha = 0.6, inherit.aes = FALSE) +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), position = dg, width = 0.15, linewidth = 0.5) +
  scale_fill_manual(values = PC, labels = sub(" \\(\\d+ media\\)$", "", names(PC))) + guides(fill = guide_legend(ncol = 1)) +
  scale_y_continuous(limits = c(0, 128), breaks = seq(0, 100, 25), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "RF genera recovered (% per cow)") +
  theme(axis.text.x = element_text(size = 7.5), legend.text = element_text(size = 7),
        legend.position = "inside", legend.position.inside = c(0.03, 0.97), legend.justification = c(0, 1),
        legend.background = element_blank(), legend.key.size = unit(0.3, "cm"))
## free(pC, type = "space", side = "b") keeps C's two-line category labels from pushing the A/B x titles down
p <- (pA | pB | free(pC, type = "space", side = "b")) + plot_layout(widths = c(1, 1, 0.9)) + tagz
save_fig(p, SD, "Fig3", 7.2, 3.3)
print(A[, .(k, insample = round(insample, 1), loco = round(loco_mean, 1), sd = round(loco_sd, 1), n_distinct_fold_panels)])
print(B[x %in% c(1, 3, 10) | (curve == "add_cows" & x == 9), .(curve, x, value)])
print(R[, .(panel, measure, mean = round(mean, 1), sd = round(sd, 1))])
