## Fig. S6: metabolic-guild carriage among CEMG- (n = 366) and RF-derived (n = 46) genomes.
## Counts are computed here from the per-genome table (per_genome_table.csv = final Table S5, route-based VFA rule r2)
## and the HydDB hydrogenase table, then asserted equal to the panel table FigS6_panel_values.tsv.
##   Fibrolytic = >=2 marker families for at least one of cellulose / hemicellulose / pectin
##   Acetate / Propionate / Butyrate = complete route (rule r2); Partial WLP = >=30% in gapseq or DRAM
##   Hydrogenase = >=1 HydDB-classified catalytic subunit (any class)
args <- commandArgs(FALSE); me <- sub("^--file=", "", args[grep("^--file=", args)])
HERE <- normalizePath(dirname(if (length(me)) me else "FigS6.R")); FIG <- dirname(HERE); ROOT <- dirname(FIG)
source(file.path(ROOT, "_common", "theme.R"))
SD <- file.path(FIG, "source_data")

g <- fread(file.path(SD, "per_genome_table.csv"), skip = 1, colClasses = "character")   # line 1 = table title
h <- fread(file.path(SD, "hydrogenase_class_per_genome_HydDB.tsv"), colClasses = "character")
stopifnot(nrow(g) == 412, nrow(h) == 412, setequal(g$genome_id, h$genome_id))
HC <- c("FeFe", "NiFe_grp1_uptake", "NiFe_grp2", "NiFe_grp3", "NiFe_grp4_Ech", "Fe_Hmd")
h[, hyd := rowSums(sapply(.SD, function(x) as.numeric(x) > 0)) > 0, .SDcols = HC]
g <- merge(g, h[, .(genome_id, hyd)], by = "genome_id")
one <- function(x) x == "1"
g[, `:=`(Fibrolytic = one(Cellulose) | one(Hemicellulose) | one(Pectin), Acetate_ = one(Acetate),
         PWLP = one(`Partial WLP`), Propionate_ = one(Propionate), Butyrate_ = one(Butyrate))]
N <- g[, .N, by = origin]; n <- setNames(N$N, N$origin); stopifnot(n[["CEMG"]] == 366, n[["RF"]] == 46)

cnt <- function(cols, labs) rbindlist(lapply(c("CEMG", "RF"), function(o) {
  s <- g[origin == o]; data.table(category = labs, origin = o, n = sapply(cols, function(c) sum(as.logical(s[[c]]))))
}))
AB <- cnt(c("Fibrolytic", "Acetate_", "PWLP", "Propionate_", "Butyrate_", "hyd"),
          c("Fibrolytic", "Acetate", "Partial WLP", "Propionate", "Butyrate", "Hydrogenase"))
AB[, pct := 100 * n / ifelse(origin == "CEMG", 366, 46)]
Cc <- rbindlist(lapply(c("CEMG", "RF"), function(o) { s <- g[origin == o]
  data.table(category = c("Cellulose", "Hemicellulose", "Pectin", "Starch"), origin = o,
             n = sapply(c("Cellulose", "Hemicellulose", "Pectin", "Starch"), function(c) sum(one(s[[c]])))) }))

## assert against the panel table (rule r2)
ref <- fread(file.path(SD, "FigS6_panel_values.tsv"))
chk <- function(pn, d, col) { r <- ref[panel == pn]
  for (i in seq_len(nrow(r))) for (o in c("CEMG", "RF")) {
    v <- d[category == r$category[i] & origin == o][[col]]
    stopifnot(abs(v - r[[o]][i]) < 0.01) } }
chk("A", AB, "n"); chk("B", AB[, .(category, origin, pct = round(pct, 2))], "pct"); chk("C", Cc, "n")
cat("counts equal FigS6_panel_values.tsv (A, B, C)\n")
fwrite(rbind(AB[, .(panel = "A", category, origin, value = n)], AB[, .(panel = "B", category, origin, value = round(pct, 2))],
             Cc[, .(panel = "C", category, origin, value = n)]), file.path(SD, "FigS6_plotted_values.tsv"), sep = "\t")

lev <- c(CEMG = "CEMG (n = 366)", RF = "RF (n = 46)")
FCOL <- setNames(COL[c("CEMG", "RF")], lev)
bars <- function(d, y, ylab, fmt) {
  d <- copy(d); d[, category := factor(category, levels = unique(category))]; d[, grp := factor(lev[origin], levels = lev)]
  ggplot(d, aes(category, get(y), fill = grp)) +
    geom_col(position = position_dodge(0.8), width = 0.75, alpha = FILL_A) +
    scale_fill_manual(values = FCOL) + scale_y_continuous(expand = expansion(mult = c(0, 0.22))) +
    labs(x = NULL, y = ylab) + th_big +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "inside",
          legend.position.inside = c(0.98, 0.98), legend.justification = c(1, 1), legend.text = element_text(size = 8.5),
          legend.key.size = unit(0.3, "cm"))
}
pA <- bars(AB, "n", "Number of genomes", function(x) x)
pB <- bars(AB, "pct", "Percentage of genomes", function(x) round(x))
pC <- bars(Cc, "n", "Number of genomes", function(x) x) + theme(legend.position.inside = c(0.02, 0.98), legend.justification = c(0, 1))
p <- (pA | pB | pC) + plot_layout(widths = c(6, 6, 4)) + tagz
save_fig(p, FIG, "FigS6", 7.2, 3.6)
