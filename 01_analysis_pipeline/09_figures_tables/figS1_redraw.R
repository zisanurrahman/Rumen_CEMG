Sys.getenv_expand <- function(s) { for (v in regmatches(s, gregexpr("\\$\\{[A-Z_]+\\}", s))[[1]]) s <- sub(v, Sys.getenv(gsub("[${}]", "", v)), s, fixed = TRUE); s }
## Fig. S1: labelling and threshold sensitivity (public rumen Kraken2 DB).
## A) genera: published NCBI-rank labelling vs GTDB-relabelled; B) species: published labelling = reference genomes
## (each custom genome is its own species-rank node) vs GTDB-species labelling. Values = T2_FigS3_values.tsv (asserted
## equal to the A1_fig3_public_sensitivity.tsv reference table by t1_t4_compute.py). Per-cow lines coloured by the higher arm.
source(file.path(path.expand(path.expand(Sys.getenv_expand("${ANALYSIS_DIR}/Revision_2026-10-21/scripts"))), "fig_common.R"))
v <- fread(file.path(TB, "T2_FigS3_values.tsv")); wt <- fread(file.path(TB, "T2_FigS3_wilcoxon_exact.tsv"))
stopifnot(nrow(v) == 108, nrow(wt) == 12)
LAB <- c("genus.published" = "NCBI-rank labelling (as published)", "genus.relabelled" = "GTDB-relabelled genera",
         "species.published" = "Reference genomes (as published)", "species.relabelled" = "GTDB species")
mk <- function(lvl, ylab) {
  d <- v[level == lvl]; w <- wt[level == lvl]
  d[, facet := factor(paste0(LAB[paste(level, labelling, sep = ".")], "\n≥", threshold, "%"),
                      levels = unlist(lapply(c("published", "relabelled"), function(l) paste0(LAB[paste(lvl, l, sep = ".")], "\n≥", c(0.001, 0.01, 0.1), "%"))))]
  w[, facet := factor(paste0(LAB[paste(level, labelling, sep = ".")], "\n≥", threshold, "%"), levels = levels(d$facet))]
  w[, txt := paste0(ifelse(cows_CEMG_gt_RF == 9, "CEMG higher", ifelse(cows_CEMG_gt_RF == 0, "RF higher", "No consistent difference")),
                    "\nCEMG > RF in ", cows_CEMG_gt_RF, "/9; ", pfmt(p_wilcoxon_exact))]
  dl <- melt(d, id.vars = c("facet", "cow"), measure.vars = c("CEMG_cumulative", "RF"), variable.name = "grp", value.name = "n")
  dl[, grp := factor(ifelse(grp == "RF", "RF", "CEMG"), levels = c("CEMG", "RF"))]
  hi <- d[, .(facet, cow, hi = ifelse(CEMG_cumulative > RF, "CEMG", ifelse(CEMG_cumulative < RF, "RF", "Shared")))]
  dl <- merge(dl, hi, by = c("facet", "cow"))
  md <- dl[, .(n = median(n)), by = .(facet, grp)]
  rng <- dl[, .(top = max(n) * 1.28, bot = min(n) * 0.9), by = facet]
  rng[, grp := factor("CEMG", levels = c("CEMG", "RF"))]
  ggplot(dl, aes(grp, n)) +
    geom_line(aes(group = cow, colour = hi), linewidth = 0.55, alpha = 0.6) +
    geom_blank(data = rng, aes(x = grp, y = top), inherit.aes = FALSE) + geom_blank(data = rng, aes(x = grp, y = bot), inherit.aes = FALSE) +
    geom_line(data = md, aes(group = 1), linetype = "dashed", linewidth = 0.8) +
    geom_point(aes(fill = grp), shape = 21, colour = "white", size = 2, stroke = 0.3, alpha = 0.9) +
    geom_text(data = w, aes(x = 1.5, y = Inf, label = txt), vjust = 1.25, size = 2.3, colour = "grey30", lineheight = 0.95, inherit.aes = FALSE) +
    scale_colour_manual(values = COL, guide = "none") + scale_fill_manual(values = COL, guide = "none") +
    facet_wrap(~facet, ncol = 3, scales = "free_y") + labs(x = NULL, y = ylab) + th +
    theme(strip.text = element_text(face = "bold", size = 7))
}
p <- mk("genus", "Genera detected") / mk("species", "Taxa detected") + tagz
save3(p, "FigS3_revised_sensitivity", 6.3, 9.6, 300)
