Sys.getenv_expand <- function(s) { for (v in regmatches(s, gregexpr("\\$\\{[A-Z_]+\\}", s))[[1]]) s <- sub(v, Sys.getenv(gsub("[${}]", "", v)), s, fixed = TRUE); s }
## Fig S5 drawn from tables/F1_FigS6*.tsv (f1_figS5_tables.py), second FAA culture labelled "FAA-2". A-C NCBI genus labels; D per plate.
source(file.path(path.expand(path.expand(Sys.getenv_expand("${ANALYSIS_DIR}/Revision_2026-11-18/scripts"))), "fig_common_v15.R"))
A <- fread(file.path(TB, "F1_FigS6A_similarity.tsv")); BC <- fread(file.path(TB, "F1_FigS6BC_richness_evenness.tsv")); D <- fread(file.path(TB, "F1_FigS6D_species_per_plate.tsv"))
stopifnot(nrow(A) == 121, nrow(BC) == 11, nrow(D) == 11, D[medium == "CBA", median_species_per_plate] == 99, D[medium == "FAA", median_species_per_plate] == 36,
          D[medium == "FAA_b", median_species_per_plate] == 89, D[medium == "GIFU", median_species_per_plate] == 35, D[medium == "GIFU", n_plates] == 8)
lab <- function(m) gsub("^FAA_b$", "FAA-2", gsub("M9_", "M9-", m))
MT <- c("Fiber (M9) media" = COL[["CEMG"]], "Rich media" = "#949494")
mtype <- function(m) ifelse(grepl("^M9", m), names(MT)[1], names(MT)[2])
ord <- BC[order(-genera_ge0.01pct), medium]
A[, `:=`(a = factor(lab(medium_a), levels = lab(ord)), b = factor(lab(medium_b), levels = rev(lab(ord))))]
pA <- ggplot(A, aes(a, b, fill = similarity_1_minus_BC)) + geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", similarity_1_minus_BC)), size = 1.9) +
  scale_fill_gradient(low = "white", high = "#1B9E77", limits = c(0, 1), breaks = c(0, 0.5, 1), name = "1 - Bray-Curtis", guide = guide_colourbar(barwidth = unit(3, "cm"))) +
  labs(x = NULL, y = NULL) + th + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right", legend.title = element_text(size = 7))
bar <- function(d, y, ylab, txt = NULL) {
  d <- copy(d); d[, m := factor(lab(medium), levels = lab(d[order(-get(y)), medium]))]; d[, t := mtype(medium)]
  p <- ggplot(d, aes(m, get(y), fill = t)) + geom_col(width = 0.75, alpha = FILL_A) + scale_fill_manual(values = MT) +
    labs(x = NULL, y = ylab) + th + theme(axis.text.x = element_text(angle = 45, hjust = 1)) + scale_y_continuous(expand = expansion(mult = c(0, 0.1)))
  if (!is.null(txt)) p <- p + geom_text(aes(label = get(txt)), vjust = -0.4, size = 2.3)
  p
}
BC[, u := paste0(medium_specific_genera, "u")]
pB <- bar(BC, "genera_ge0.01pct", "Genera (>= 0.01%)", "u")
pC <- bar(BC, "pielou_evenness", "Pielou evenness")
D[, nlab := ifelse(n_plates < 9, paste0("n = ", n_plates), "")]
pD <- bar(D, "median_species_per_plate", "Median species per plate") + geom_errorbar(aes(ymin = min, ymax = max), width = 0.2, linewidth = 0.4) +
  geom_text(aes(y = max, label = nlab), vjust = -0.5, size = 2.2)
p <- (pA | pB) / (pC | pD) + plot_layout(guides = "collect") + tagz & theme(legend.position = "bottom")
save3(p, "FigS6_v15_FAA2", 9, 7.5, 300)
