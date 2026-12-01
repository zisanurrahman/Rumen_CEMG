## Fig. S1: genus-level sensitivity of CEMG vs RF
## recovery to labelling (NCBI rank vs GTDB) and relative-abundance threshold (Kraken2, public rumen DB).
## Single panel, no panel tag.
## Inputs: ../source_data/FigS1_values.tsv, FigS1_wilcoxon_exact.tsv.
args <- commandArgs(FALSE); me <- normalizePath(sub("--file=", "", args[grep("--file=", args)]))
HERE <- dirname(me); FIGDIR <- dirname(HERE); SD <- file.path(FIGDIR, "source_data")
source(file.path(dirname(FIGDIR), "_common", "theme.R"))
v  <- fread(file.path(SD, "FigS1_values.tsv"))[level == "genus"]
wt <- fread(file.path(SD, "FigS1_wilcoxon_exact.tsv"))[level == "genus"]
stopifnot(nrow(v) == 54, nrow(wt) == 6)
LAB <- c(published = "NCBI-assigned genera", relabelled = "GTDB-assigned genera")
lev <- unlist(lapply(c("published", "relabelled"), function(l) paste0(LAB[l], "\n≥", c(0.001, 0.01, 0.1), "%")))
v[,  facet := factor(paste0(LAB[labelling], "\n≥", threshold, "%"), levels = lev)]
wt[, facet := factor(paste0(LAB[labelling], "\n≥", threshold, "%"), levels = lev)]
wt[, txt := wsr(p_wilcoxon_exact)]
dl <- melt(v, id.vars = c("facet", "cow"), measure.vars = c("CEMG_cumulative", "RF"), variable.name = "grp", value.name = "n")
dl[, grp := factor(ifelse(grp == "RF", "RF", "CEMG"), levels = c("CEMG", "RF"))]
hi <- v[, .(facet, cow, hi = ifelse(CEMG_cumulative > RF, "CEMG", ifelse(CEMG_cumulative < RF, "RF", "Shared")))]
dl <- merge(dl, hi, by = c("facet", "cow"))
md <- dl[, .(n = median(n)), by = .(facet, grp)]
rng <- dl[, .(top = max(n) * 1.18, bot = min(n) * 0.9), by = facet]; rng[, grp := factor("CEMG", levels = c("CEMG", "RF"))]
p <- ggplot(dl, aes(grp, n)) +
  geom_line(aes(group = cow, colour = hi), linewidth = 0.55, alpha = 0.6) +
  geom_blank(data = rng, aes(x = grp, y = top), inherit.aes = FALSE) + geom_blank(data = rng, aes(x = grp, y = bot), inherit.aes = FALSE) +
  geom_line(data = md, aes(group = 1), linetype = "dashed", linewidth = 0.8) +
  geom_point(aes(fill = grp), shape = 21, colour = "white", size = 2, stroke = 0.3, alpha = 0.9) +
  geom_text(data = wt, aes(x = 1.5, y = Inf, label = txt), vjust = 1.6, size = 3.0, fontface = "italic", colour = "grey35", inherit.aes = FALSE) +
  scale_colour_manual(values = COL, guide = "none") + scale_fill_manual(values = COL, guide = "none") +
  facet_wrap(~facet, ncol = 3, scales = "free_y") + labs(x = "Metagenome Type", y = "Genera detected") + th_big +
  theme(strip.text = element_text(face = "bold", size = 8.5, lineheight = 0.95))
save_fig(p, FIGDIR, "FigS1", 7.2, 5.8)
