## Fig. S8: sensitivity of the CEMG vs RF virome comparisons to the viral caller (geNomad, VirSorter2, union).
## A pooled vOTUs CEMG-only / shared / RF-only; B cumulative vOTU richness per cow (full depth);
## C vOTU richness at 3 M read pairs (CEMG = median per plate); D CheckV gene content and quality of contigs by caller.
## Source: ../source_data (FigS8_*.tsv, caller_call_quality.tsv).
## Panels A-C are asserted equal to the final Table S9 (caller_sensitivity_table.csv); panel D values are not in Table S9.
args <- commandArgs(FALSE); me <- sub("^--file=", "", args[grep("^--file=", args)])
HERE <- normalizePath(dirname(if (length(me)) me else "FigS8.R")); FIG <- dirname(HERE); ROOT <- dirname(FIG)
source(file.path(ROOT, "_common", "theme.R"))
SD <- file.path(FIG, "source_data")

SETL <- c(genomad = "geNomad", vs2 = "VirSorter2", union = "geNomad +\nVirSorter2")
A <- fread(file.path(SD, "FigS8_tags.tsv")); P <- fread(file.path(SD, "FigS8_paired.tsv"), colClasses = list(numeric = c("CEMG", "RF")))
S <- fread(file.path(SD, "FigS8_stats.tsv")); Q <- fread(file.path(SD, "caller_call_quality.tsv"))
T9 <- fread(file.path(SD, "caller_sensitivity_table.csv"), skip = 1, colClasses = "character")
t9 <- function(m, s) T9[metric == m][[s]]
stopifnot(nrow(A) == 9, nrow(P) == 54, nrow(S) == 6)

## --- assertions against Table S9 ---------------------------------------------------------------
for (s in names(SETL)) {
  a <- A[set == s]
  stopifnot(sum(a$n_vOTUs) == as.numeric(t9("vOTUs_total", s)),
            a[class == "CEMG-only", n_vOTUs] == as.numeric(t9("vOTUs_CEMG-only", s)),
            a[class == "RF-only", n_vOTUs] == as.numeric(t9("vOTUs_RF-only", s)),
            a[class == "shared", n_vOTUs] == as.numeric(t9("vOTUs_shared", s)),
            a[class == "CEMG-only", pct] == as.numeric(t9("pct_CEMG-only", s)),
            a[class == "RF-only", pct] == as.numeric(t9("pct_RF-only", s)))
  for (pn in c("B", "D")) {           # source-table panel D = figure panel C (3 M read pairs)
    d <- P[set == s & panel == pn]; st <- S[set == s & panel == pn]; key <- paste0("Fig7", pn, "_")
    gt <- sprintf("%d/9", sum(d$CEMG > d$RF))
    ex <- wilcox.test(d$CEMG, d$RF, paired = TRUE, exact = TRUE)$p.value
    stopifnot(median(d$CEMG) == as.numeric(t9(paste0(key, "median_CEMG"), s)),
              median(d$RF) == as.numeric(t9(paste0(key, "median_RF"), s)),
              gt == st$CEMG_gt_RF_cows, gt == t9(paste0(key, "CEMG_gt_RF_cows"), s),
              abs(st$exact_p - as.numeric(t9(paste0(key, "exact_p"), s))) < 1e-4,
              abs(ex - st$exact_p) < 1e-3)
  }
}
cat("panels A-C equal Table S9 (totals, classes, %, medians, CEMG>RF counts, exact p recomputed)\n")

## --- A -------------------------------------------------------------------------------------------
A[, cls := factor(c("CEMG-only" = "CEMG", shared = "Shared", "RF-only" = "RF")[class], levels = c("CEMG", "Shared", "RF"))]
A[, setl := factor(SETL[set], levels = SETL)]
At <- A[, .(n = sum(n_vOTUs)), by = setl]
pA <- ggplot(A, aes(setl, n_vOTUs, fill = cls)) +
  geom_col(width = 0.65, alpha = FILL_A, position = position_stack(reverse = TRUE)) +
  geom_text(data = A[cls != "Shared"], aes(label = sprintf("%.1f%%", pct)),
            position = position_stack(vjust = 0.5, reverse = TRUE), size = 2.9, lineheight = 0.9) +
  scale_fill_manual(values = COL, breaks = c("CEMG", "RF"), labels = c(CEMG = "CEMG-only", RF = "RF-only")) +
  scale_y_continuous(labels = function(x) format(x / 1000, trim = TRUE, drop0trailing = TRUE), expand = expansion(mult = c(0, 0.03))) +
  labs(x = NULL, y = "vOTUs (combined catalog, ×10³)") + th_big + theme(axis.text.x = element_text(size = 8.5, angle = 45, hjust = 1, lineheight = 0.9))

## --- B / C paired panels -----------------------------------------------------------------------------
pp <- function(pn, ylab) {
  d <- melt(P[panel == pn], id.vars = c("set", "cow"), measure.vars = c("CEMG", "RF"), variable.name = "grp", value.name = "n")
  SL1 <- gsub("\n", " ", SETL); d[, setl := factor(SL1[set], levels = SL1)]
  md <- d[, .(n = median(n)), by = .(setl, grp)]
  s <- S[panel == pn][, setl := factor(SL1[set], levels = SL1)]
  s[, lab := wsr(exact_p)]
  ggplot(d, aes(grp, n)) + geom_line(aes(group = cow), colour = "grey65", linewidth = 0.5) +
    geom_line(data = md, aes(group = 1), linetype = "dashed", linewidth = 0.9) +
    geom_point(aes(fill = grp), shape = 21, colour = "white", size = 2, alpha = 0.85) +
    geom_text(data = s, aes(x = 1.5, y = Inf, label = lab), vjust = 1.6, size = 2.7, fontface = "italic",
              colour = "grey35", inherit.aes = FALSE) +
    facet_wrap(~setl, nrow = 1, scales = "free_y") + scale_fill_manual(values = COL, guide = "none") +
    scale_y_continuous(labels = function(x) format(x / 1000, trim = TRUE, drop0trailing = TRUE), expand = expansion(mult = c(0.06, 0.2))) +
    labs(x = "Metagenome Type", y = ylab) + th_big + theme(strip.text = element_text(size = 9, lineheight = 0.9))
}
pB <- pp("B", "Cumulative vOTU richness\nper cow (×10³)")
pC <- pp("D", "vOTU richness at\n3 M read pairs (×10³)")

## --- D call quality ---------------------------------------------------------------------------------
qm <- c(pct_zero_viral_genes = "No viral\ngenes", pct_host_gt_viral_genes = "Host >\nviral\ngenes", pct_ge_medium = "≥ Medium\nquality")
Qd <- Q[metric %in% names(qm) & class != "vOTU_level"][, value := as.numeric(value)]
stopifnot(nrow(Qd) == 18)
Qd[, met := factor(qm[metric], levels = qm)]
Qd[, cl := factor(c(genomad_only = "geNomad only", both = "Both", vs2_only = "VirSorter2 only")[class],
                  levels = c("geNomad only", "Both", "VirSorter2 only"))]
fwrite(Qd[, .(arm, class, metric, value)], file.path(SD, "FigS8D_plotted_values.tsv"), sep = "\t")
pD <- ggplot(Qd, aes(met, value, fill = cl)) +
  geom_col(position = position_dodge(0.8), width = 0.75, alpha = FILL_A) +
  facet_wrap(~arm, nrow = 1) +
  scale_fill_manual(values = c("geNomad only" = "#1B9E77", Both = "#666666", "VirSorter2 only" = "#7570B3")) +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.03))) +
  labs(x = NULL, y = "Percentage of viral contigs") + th_big +
  theme(axis.text.x = element_text(size = 8.5, lineheight = 0.85), legend.key.size = unit(0.3, "cm"),
        plot.margin = margin(5.5, 5.5, 5.5, 22))

p <- wrap_plots(A = pA, B = free(pB, side = "l"), C = free(pC, side = "l"), D = pD, design = "AD\nBB\nCC") + plot_layout(widths = c(1.1, 1.8), heights = c(1.15, 1, 1)) + tagz
save_fig(p, FIG, "FigS8", 7.2, 9.6)
