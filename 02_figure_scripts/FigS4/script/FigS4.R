## Fig. S4: A) mean relative abundance (% of genus-assigned reads, Kraken2 genus level, NCBI genera, mean of 9 cows)
## of 24 a-priori rumen genera in five guilds across ten media (FAA + FAA-2 combined); log colour scale, values printed
## for cells >= 0.5%. B) composition: six rumen fermentative genera / Corynebacterium + Proteus / other genera.
## Inputs: ../source_data/FigS4A_heatmap.tsv, FigS4B_composition.tsv.
args <- commandArgs(FALSE); me <- normalizePath(sub("--file=", "", args[grep("--file=", args)]))
HERE <- dirname(me); FIGDIR <- dirname(HERE); SD <- file.path(FIGDIR, "source_data")
source(file.path(dirname(FIGDIR), "_common", "theme.R"))
A  <- fread(file.path(SD, "FigS4A_heatmap.tsv"), colClasses = list(character = "label"))
Bt <- fread(file.path(SD, "FigS4B_composition.tsv"))
A[, guild := sub("^Fibre-", "Fiber-", guild)]
stopifnot(nrow(A) == 240, nrow(Bt) == 10, length(unique(A$genus)) == 24)
mlab <- function(m) gsub("_", "-", m)
ord <- Bt[order(medium_order), medium]
GCOL <- c("Fibrolytic" = "#1B9E77", "Fiber-assoc/pectin" = "#66A61E", "Amylo/saccharolytic" = "#E6AB02",
          "Proteolytic/amino-acid" = "#7570B3", "Lactate/propionate" = "#E7298A")
gen <- unique(A[, .(guild, genus)])
A[, `:=`(m = factor(mlab(medium), levels = mlab(ord)), g = factor(genus, levels = rev(gen$genus)), v = pmax(mean_rel_abundance_pct, 0.02))]
pA <- ggplot(A, aes(m, g, fill = v)) + geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = label), size = 2.9, colour = ifelse(A$mean_rel_abundance_pct > 8, "white", "grey15")) +
  geom_point(data = gen[, .(guild = factor(guild, levels = names(GCOL)), g = factor(genus, levels = rev(gen$genus)))],
             aes(x = 0.3, y = g, colour = guild), inherit.aes = FALSE, size = 0, alpha = 0) +
  scale_colour_manual(values = GCOL, name = "Guild", guide = guide_legend(override.aes = list(size = 3, alpha = 1), nrow = 2, order = 2)) +
  scale_fill_gradientn(colours = c("#FBFBF5", "#D7E8B4", "#8CC269", "#1FA187", "#155E52"), trans = "log10", limits = c(0.02, 60),
                       oob = scales::squish, breaks = c(0.1, 1, 10), labels = c("0.1", "1", "10"), name = "Mean rel. abund. (%)", guide = guide_colourbar(barwidth = unit(5, "cm"), barheight = unit(0.35, "cm"), order = 1)) +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) + labs(x = NULL, y = NULL) +
  th_big + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9, colour = "black"),
        axis.text.y = element_text(face = "italic", size = 9, colour = rev(GCOL[gen$guild])),
        legend.title = element_text(size = 9, face = "bold"), legend.box = "vertical", legend.box.just = "left")
Bl <- melt(Bt, id.vars = c("medium", "medium_order"), measure.vars = c("six_rumen_fermentative_pct", "corynebacterium_proteus_pct", "other_pct"),
           variable.name = "k", value.name = "pct")
KL <- c(six_rumen_fermentative_pct = "Six rumen fermentative genera", corynebacterium_proteus_pct = "Corynebacterium + Proteus", other_pct = "Other genera")
Bl[, `:=`(k = factor(KL[as.character(k)], levels = rev(KL)), m = factor(mlab(medium), levels = mlab(ord)))]
pB <- ggplot(Bl, aes(m, pct, fill = k)) + geom_col(width = 0.8, alpha = FILL_A) +
  geom_text(data = Bl[k != "Other genera" & pct >= 8], aes(label = sprintf("%.0f", pct)), position = position_stack(vjust = 0.5), size = 3.1) +
  scale_fill_manual(values = c("Six rumen fermentative genera" = "#1B9E77", "Corynebacterium + Proteus" = "#D95F02", "Other genera" = "#666666"),
                    breaks = KL, labels = c("Six rumen fermentative genera", expression(italic("Corynebacterium") ~ "+" ~ italic("Proteus")), "Other genera")) +
  scale_y_continuous(limits = c(0, 100.01), expand = expansion(mult = c(0, 0.01))) + labs(x = NULL, y = "Community (%)") + th_big +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.text = element_text(size = 9))
p <- pA / free(pB, type = "label", side = "l") + plot_layout(heights = c(3.3, 1)) + tagz
save_fig(p, FIGDIR, "FigS4", 7.2, 11.4)
print(Bt[order(medium_order), .(medium, six = round(six_rumen_fermentative_pct), cp = round(corynebacterium_proteus_pct), oth = round(other_pct))])
