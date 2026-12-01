## Fig. 4 - Culture enrichment improves genome recovery.
## A) completeness vs contamination of MAGs (CheckM2 >= 50%, <= 10%); B) % HQ / near-complete MAGs per arm;
## C) read pairs entering each assembly vs MAGs per cow; D) phylum composition of the 412 dereplicated genomes (GTDB R232).
## Inputs (../source_data): Fig4_checkm2_bins_both_arms.tsv, Fig4_percow_recovery.tsv, Fig4D_phyla.tsv
## Same data and rules as 01_analysis_pipeline/09_figures_tables/g1_fig4_draw.R.
get_dir <- function() {
  a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
}
HERE <- get_dir(); FIG <- dirname(HERE); SD <- file.path(FIG, "source_data")
source(file.path(dirname(FIG), "_common", "theme.R"))

b  <- fread(file.path(SD, "Fig4_checkm2_bins_both_arms.tsv"))
pc <- fread(file.path(SD, "Fig4_percow_recovery.tsv"))
ph <- fread(file.path(SD, "Fig4D_phyla.tsv"))
m <- b[is_MAG_50_10 == 1]
stopifnot(nrow(b) == 898, nrow(m[arm == "CEMG"]) == 721, nrow(m[arm == "RF"]) == 51, sum(ph$n) == 412)
m[, arm := factor(arm, levels = c("CEMG", "RF"))]
cat(sprintf("median completeness of MAGs: CEMG %.1f, RF %.1f\n", median(m[arm == "CEMG", completeness]), median(m[arm == "RF", completeness])))

## A
pA <- ggplot(m, aes(completeness, contamination, colour = arm)) +
  geom_vline(xintercept = 90, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
  geom_hline(yintercept = 5, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
  geom_point(size = 1.1, alpha = FILL_A, stroke = 0) +
  scale_colour_manual(values = COL, labels = c(sprintf("CEMG (n = %d)", sum(m$arm == "CEMG")), sprintf("RF (n = %d)", sum(m$arm == "RF")))) +
  guides(colour = guide_legend(override.aes = list(size = 2.2, alpha = 1))) +
  scale_x_continuous(limits = c(50, 100)) + scale_y_continuous(limits = c(0, 10)) +
  labs(x = "Completeness (%)", y = "Contamination (%)")

## B
q  <- m[, .(HQ = 100 * mean(is_HQ_90_5), NC = 100 * mean(is_NC_95_5), n = .N), by = arm]
ql <- melt(q, id.vars = c("arm", "n"), variable.name = "tier", value.name = "pct")
ql[, tier := factor(tier, levels = c("HQ", "NC"), labels = c("High quality", "Near-complete"))]
pB <- ggplot(ql, aes(tier, pct, fill = arm)) +
  geom_col(position = position_dodge(0.8), width = 0.75, alpha = FILL_A) +
  scale_fill_manual(values = COL) + scale_y_continuous(limits = c(0, 70), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "MAG quality tier", y = "MAGs (%)")

## C
pc[, arm := factor(arm, levels = c("CEMG", "RF"))]
pC <- ggplot(pc, aes(assembly_read_pairs_M, MAGs, colour = arm)) +
  geom_point(size = 2.2, alpha = 0.85) +
  ggrepel::geom_text_repel(data = pc[arm == "CEMG"], aes(label = cow), size = 2.8, seed = 1, min.segment.length = 0,
                           box.padding = 0.3, max.overlaps = Inf, show.legend = FALSE, family = "Helvetica") +
  ggrepel::geom_text_repel(data = pc[arm == "RF"], aes(label = cow), size = 2.8, seed = 3, min.segment.length = 0,
                           box.padding = 0.35, force = 4, nudge_y = 12, direction = "both", segment.size = 0.25,
                           max.overlaps = Inf, show.legend = FALSE, family = "Helvetica") +
  scale_colour_manual(values = COL) + scale_y_continuous(limits = c(0, 105), expand = expansion(mult = c(0.02, 0.02))) +
  labs(x = "Read pairs sequenced (M)", y = "MAGs per cow")

## D (order by count)
ph[, phylum := factor(phylum, levels = ph[order(-n), phylum])]
pD <- ggplot(ph, aes(phylum, n)) +
  geom_col(fill = COL[["Shared"]], alpha = FILL_A, width = 0.75) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(x = "Phylum", y = "Genomes (n = 412)") + theme(axis.text.x = element_text(angle = 40, hjust = 1))

## Layout: one axis-title size everywhere, tight x-title gap, less white space between panels.
## free(type = "space", side = "b") stops B's 3-line and D's angled tick labels from pushing the A/C x titles down.
## text sizes: axis titles 10.5 pt, tick labels 9 pt, legend 9 pt, cow labels in C ~8 pt
TS_TITLE <- 10.5; TS_TEXT <- 9; TS_LEG <- 9
tight <- theme(axis.title = element_text(size = TS_TITLE, face = "bold"),
               axis.title.x = element_text(size = TS_TITLE, face = "bold", margin = margin(t = 3)),
               axis.text = element_text(size = TS_TEXT, colour = "black"),
               legend.text = element_text(size = TS_LEG),
               plot.margin = margin(2, 4, 2, 2))
pA <- pA + tight; pB <- pB + tight; pC <- pC + tight; pD <- pD + tight
## row-2 bottom room for D's angled labels + title (D is freed so it does not push C's x title down)
pC <- pC + theme(plot.margin = margin(2, 4, 46, 2))
p <- wrap_plots(pA, free(pB, type = "space", side = "b"), pC, free(pD, type = "space", side = "b"), ncol = 2) + tagz
save_fig(p, FIG, "Fig4", 7.2, 6.0)
