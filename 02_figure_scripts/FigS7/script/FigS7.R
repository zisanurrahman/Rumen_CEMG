## Fig. S7: FBA evidence categories for acetate, propionate and butyrate production among the 134
## CEMG-derived genomes passing CheckM2 HQ (>=90% completeness, <=5% contamination; mimag_tier "HQ*") and GUNC.
## Category = share of predicted production flux retained after blocking all gap-filled reactions:
## strong (>=50%), partial (5-<50%), marginal (<5%), gap-filled, not producible; genomes whose model has no
## exchange reaction for the product are "No exchange" (not assessable).
## Source: ../source_data/p3_model_grade.tsv, p3_gapfill_dependence.tsv
args <- commandArgs(FALSE); me <- sub("^--file=", "", args[grep("^--file=", args)])
HERE <- normalizePath(dirname(if (length(me)) me else "FigS7.R")); FIG <- dirname(HERE); ROOT <- dirname(FIG)
source(file.path(ROOT, "_common", "theme.R"))
SD <- file.path(FIG, "source_data")

mg <- fread(file.path(SD, "p3_model_grade.tsv"))
hq <- mg[origin == "CEMG" & mimag_tier == "HQ*" & gunc_pass == TRUE, genome_id]
stopifnot(length(hq) == 134)
gf <- fread(file.path(SD, "p3_gapfill_dependence.tsv"))[genome_id %in% hq & product %in% c("acetate", "propionate", "butyrate")]

LV <- c("No exchange", "Not assessable", "Gap-filled", "Marginal", "Partial", "Strong")
rec <- c(evidence_strong = "Strong", evidence_partial = "Partial", evidence_marginal = "Marginal",
         gapfill_dependent = "Gap-filled", not_producible = "Not assessable")
d <- gf[, .N, by = .(product, grade)][, cls := rec[grade]]
stopifnot(!anyNA(d$cls))
ne <- gf[, .(assessed = .N), by = product][, .(product, cls = "No exchange", N = 134 - assessed)][N > 0]
d <- rbind(d[, .(product, cls, N)], ne)
d[, `:=`(pct = 100 * N / 134, product = factor(tools::toTitleCase(product), levels = c("Acetate", "Propionate", "Butyrate")),
         cls = factor(cls, levels = LV))]
stopifnot(all(abs(d[, sum(pct), by = product]$V1 - 100) < 1e-6), d[product == "Butyrate" & cls == "No exchange", N] == 68)
setorder(d, product, cls)
fwrite(d, file.path(SD, "FigS7_plotted_values.tsv"), sep = "\t")
print(dcast(d, cls ~ product, value.var = "N", fill = 0))

FILL <- setNames(c("#949494", "#D9D2C5", "#E6AB02", "#BFE0CE", "#6FBF9A", COL[["CEMG"]]), LV)
p <- ggplot(d, aes(product, pct, fill = cls)) +
  geom_col(width = 0.62, alpha = FILL_A, colour = "white", linewidth = 0.3, position = position_stack(reverse = TRUE)) +
  scale_fill_manual(values = FILL, breaks = rev(LV), name = "FBA evidence") +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE, title.position = "top")) +
  scale_y_continuous(breaks = seq(0, 100, 25), expand = expansion(0)) + coord_cartesian(ylim = c(0, 100)) +
  labs(x = NULL, y = "Percentage of genomes") + th_big +
  theme(legend.title = element_text(size = 9, face = "bold"), legend.text = element_text(size = 8.5),
        legend.justification = "left", legend.key.size = unit(0.32, "cm"))
save_fig(p, FIG, "FigS7", 3.8, 4.2)
