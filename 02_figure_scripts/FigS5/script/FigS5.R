## Fig. S5: community structure across enrichment media at genus and species level.
## A similarity (1 - Bray-Curtis, Kraken2 genus, >=0.01%, NCBI genus labels, custom rumen + PlusPFP)
## B genus richness per medium with medium-specific genera ("u")   C Pielou evenness per medium
## D median MetaPhlAn4 species per plate (>=0.01%), range bars; FAA and FAA-2 separate; GIFU n = 8.
## Source: ../source_data/F1_FigS6*.tsv.
## Colouring: green, anaerobe and fiber media; grey, rich media.
## anaerobe/fiber = FAA, FAA-2, CBA, M9-cellulose, M9-xylan, M9-inulin.
args <- commandArgs(FALSE); me <- sub("^--file=", "", args[grep("^--file=", args)])
HERE <- normalizePath(dirname(if (length(me)) me else "FigS5.R")); FIG <- dirname(HERE); ROOT <- dirname(FIG)
source(file.path(ROOT, "_common", "theme.R"))
SD <- file.path(FIG, "source_data")

A  <- fread(file.path(SD, "FigS5A_similarity.tsv"))
BC <- fread(file.path(SD, "FigS5BC_richness_evenness.tsv"))
D  <- fread(file.path(SD, "FigS5D_species_per_plate.tsv"))
stopifnot(nrow(A) == 121, nrow(BC) == 11, nrow(D) == 11,
          D[medium == "CBA", median_species_per_plate] == 99, D[medium == "FAA_b", median_species_per_plate] == 89,
          D[medium == "GIFU", n_plates] == 8)

lab <- function(m) gsub("^FAA_b$", "FAA-2", gsub("M9_", "M9-", m))
TYPE_COL <- c("Anaerobe and fiber media" = COL[["CEMG"]], "Rich media" = "#949494")
ANAER <- c("FAA", "FAA_b", "CBA", "M9_cellulose", "M9_xylan", "M9_inulin")
mtype <- function(m) ifelse(m %in% ANAER, names(TYPE_COL)[1], names(TYPE_COL)[2])
small <- th_big + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8.5), axis.text.y = element_text(size = 8.5))

## A: similarity heatmap, media ordered by genus richness
ord <- BC[order(-genera_ge0.01pct), medium]
A[, `:=`(a = factor(lab(medium_a), levels = lab(ord)), b = factor(lab(medium_b), levels = rev(lab(ord))))]
pA <- ggplot(A, aes(a, b, fill = similarity_1_minus_BC)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", similarity_1_minus_BC)), size = 1.9) +
  scale_fill_gradient(low = "#F7FBF9", high = COL[["CEMG"]], limits = c(0, 1), breaks = c(0, 0.5, 1),
                      labels = c("0", "0.5", "1"), name = "1 − Bray-Curtis") +
  coord_fixed() + labs(x = NULL, y = NULL) + small +
  theme(axis.ticks = element_blank(), panel.border = element_blank(), legend.position = "bottom",
        legend.title = element_text(size = 9, vjust = 0.85), legend.key.height = unit(0.25, "cm"),
        legend.key.width = unit(0.8, "cm"), legend.text = element_text(size = 8.5))

bar <- function(d, y, ylab) {
  d <- copy(d); d[, m := factor(lab(medium), levels = lab(d[order(-get(y)), medium]))]; d[, t := mtype(medium)]
  ggplot(d, aes(m, get(y), fill = t)) + geom_col(width = 0.75, alpha = FILL_A) +
    scale_fill_manual(values = TYPE_COL, name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) + labs(x = NULL, y = ylab) + small
}
## B: genus richness + unique genera
BC[, u := paste0(medium_specific_genera, "u")]
pB <- bar(BC, "genera_ge0.01pct", "Genera per medium\n(≥0.01%)") +
  geom_text(aes(label = u), vjust = -0.4, size = 2.8, colour = "#7570B3") +
  theme(legend.position = "inside", legend.position.inside = c(0.98, 0.98), legend.justification = c(1, 1))
## C: Pielou evenness
pC <- bar(BC, "pielou_evenness", "Pielou evenness") + theme(legend.position = "none")
## D: median species per plate with range
D[, nlab := ifelse(n_plates < 9, paste0("n = ", n_plates), "")]
pD <- bar(D, "median_species_per_plate", "Median species per\nplate (≥0.01%)") +
  geom_errorbar(aes(ymin = min, ymax = max), width = 0.25, linewidth = 0.35) +
  geom_text(aes(y = max, label = nlab), vjust = -0.5, size = 2.8) + theme(legend.position = "none")

p <- (wrap_elements(full = pA) | pB) / (pC | pD) + plot_layout(widths = c(1, 1)) + tagz
save_fig(p, FIG, "FigS5", 7.2, 7.4)
