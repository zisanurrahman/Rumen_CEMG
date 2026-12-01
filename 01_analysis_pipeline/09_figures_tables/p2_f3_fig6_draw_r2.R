Sys.getenv_expand <- function(s) { for (v in regmatches(s, gregexpr("\\$\\{[A-Z_]+\\}", s))[[1]]) s <- sub(v, Sys.getenv(gsub("[${}]", "", v)), s, fixed = TRUE); s }
## Fig 6 drawn entirely from tables (no pixel reuse).
## A: tables/F3_Fig6A_values.tsv (objective rule, >= 4 hydrogenase-carrying CEMG genomes per GTDB genus; p2_f3_fig6_tables.py)
## B-C: tables/F3_Fig6B_families.tsv, F3_Fig6C_taxa.tsv (make_figS12 logic, 11 media incl. FAA-2; * enriched, dagger depleted, BH q < 0.05)
## D-E: tables/F3_Fig6DE_values_r2.tsv (route rule r2; p2_f3_fig6DE_tables_r2.py). If absent, only A-C are drawn.
source(file.path(path.expand(path.expand(Sys.getenv_expand("${ANALYSIS_DIR}/Revision_2026-11-18/scripts"))), "fig_common_v15.R"))
A <- fread(file.path(TB, "F3_Fig6A_values.tsv")); stopifnot(nrow(A) == 17, all(A$carriers >= 4), A[genus == "Butyrivibrio", carriers] == 11, all(A$NiFe_grp2 == 0))
A[, gl := factor(gsub("_", " ", genus), levels = rev(gsub("_", " ", genus)))]
Al <- melt(A, id.vars = c("gl", "carriers"), measure.vars = c("FeFe", "Ech_NiFe_grp4", "NiFe_grp1"), variable.name = "cls", value.name = "n")
CLS <- c(FeFe = "[FeFe]", Ech_NiFe_grp4 = "[NiFe] group-4 / Ech", NiFe_grp1 = "[NiFe] group-1 (uptake)")
CCOL <- c("[FeFe]" = "#7FB539", "[NiFe] group-4 / Ech" = "#8F86C6", "[NiFe] group-1 (uptake)" = "#B48A3C")
Al[, cls := factor(CLS[as.character(cls)], levels = rev(CLS))]
At <- Al[, .(tot = sum(n)), by = .(gl, carriers)]
pA <- ggplot(Al, aes(n, gl, fill = cls)) + geom_col(width = 0.72, alpha = 0.85) +
  geom_text(data = At, aes(tot, gl, label = carriers), inherit.aes = FALSE, hjust = -0.35, size = 2.3, colour = "grey25") +
  scale_fill_manual(values = CCOL, breaks = unname(CLS)) + scale_x_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Genomes carrying each hydrogenase class", y = NULL) + th +
  theme(axis.text.y = element_text(face = "italic"), legend.position = "top", legend.text = element_text(size = 6.8))
## heatmaps
MED <- c("M9_cellulose", "M9_xylan", "M9_inulin", "FAA", "FAA_b", "CBA", "PEA", "YCFAG", "BHI", "RM02", "GIFU")
MLAB <- c(M9_cellulose = "M9 (+Cellulose)", M9_xylan = "M9 (+Xylan)", M9_inulin = "M9 (+Inulin)", FAA_b = "FAA-2")
mlab <- function(m) ifelse(m %in% names(MLAB), MLAB[m], m)
heat <- function(d, rowlab, strip, scol, slevels, key = TRUE) {
  d <- copy(d); d[, row := factor(rowlab, levels = rev(rowlab))]
  L <- melt(d, id.vars = c("row", strip), measure.vars = MED, variable.name = "medium", value.name = "e")
  L[, medium := factor(mlab(as.character(medium)), levels = mlab(MED))]
  L[, ec := pmax(pmin(e, 2), -2)]
  S <- unique(L[, c("row", strip), with = FALSE]); setnames(S, strip, "s"); S[, s := factor(s, levels = slevels)]
  ps <- ggplot(S, aes(1, row, fill = s)) + geom_tile(width = 1) +
    geom_text(data = S[, .(y = mean(as.numeric(row)), k = .N), by = s][k >= 3], aes(1, y, label = s), inherit.aes = FALSE, angle = 90, colour = "white", fontface = "bold", size = 2.3) +
    scale_fill_manual(values = scol, guide = "none") + scale_x_continuous(expand = c(0, 0)) + labs(x = NULL, y = NULL) + th +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.border = element_blank(), axis.text.y = element_text(size = 7))
  ph <- ggplot(L, aes(medium, row, fill = ec)) + geom_tile(colour = "white", linewidth = 0.3) +
    geom_vline(xintercept = 3.5, linewidth = 0.9) +
    scale_fill_gradientn(colours = c("#4A7BB7", "#98CAE1", "#F7F7F7", "#FDB366", "#C0392B"), limits = c(-2, 2), breaks = -2:2,
                         labels = c("0.25x", "0.5x", "1x", "2x", "4x"), name = "Enrichment vs medium\ndetection rate (log2)") +
    scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) + labs(x = NULL, y = NULL) + th +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.text.x = element_text(angle = 40, hjust = 1, size = 7),
          legend.title = element_text(size = 7), legend.key.width = unit(0.7, "cm"), legend.key.height = unit(0.25, "cm"))
  if (!key) ph <- ph + theme(legend.position = "none")
  list(ps = ps, ph = ph)
}
B <- fread(file.path(TB, "F3_Fig6B_families.tsv"), encoding = "UTF-8", colClasses = list(character = "mark"))
stopifnot(nrow(B) == 22, !("CE12" %in% B$family), sum(B$mark == "*") == 16, sum(B$mark != "*" & B$mark != "") == 2)
B[, mk := ifelse(mark == "*", "*", ifelse(mark == "", "", "†"))]
GCOL <- c(Cellulose = "#7B6DB5", Hemicellulose = "#E3A92B", Pectin = "#6AA84F", Starch = "#D9652B")
B[, gs := tools::toTitleCase(guild)]
hb <- heat(B, sprintf("%s%s (n = %d)", B$family, B$mk, B$n), "gs", GCOL, names(GCOL))
C <- fread(file.path(TB, "F3_Fig6C_taxa.tsv")); stopifnot(nrow(C) == 9)
PCOL <- c(Bacillota = "#7B6DB5", Bacteroidota = "#6AA84F", Actinomycetota = "#D9652B")
hc <- heat(C, sprintf("%s (n = %d)", C$family, C$n), "phylum", PCOL, names(PCOL), key = FALSE)
hc$ps <- hc$ps + theme(axis.text.y = element_text(face = "italic", size = 7))
DEF <- file.path(TB, "F3_Fig6DE_values_r2.tsv")
if (file.exists(DEF)) {
  DE <- fread(DEF)
  stopifnot(all(c("panel", "vfa", "group", "n_genomes", "n_called", "pct") %in% names(DE)))
  bars <- function(d, ylab, cols) {
    d <- copy(d); d[, vfa := factor(vfa, levels = c("Acetate", "Propionate", "Butyrate"))]; d[, group := factor(group, levels = names(cols))]
    ggplot(d, aes(vfa, pct, fill = group)) + geom_col(position = position_dodge(0.8), width = 0.75, alpha = FILL_A) +
      geom_text(aes(label = sprintf("%.0f", pct)), position = position_dodge(0.8), vjust = -0.4, size = 2.4) +
      scale_fill_manual(values = cols) + scale_y_continuous(limits = c(0, 105), breaks = seq(0, 100, 25), expand = expansion(mult = c(0, 0))) +
      labs(x = NULL, y = ylab) + th + theme(legend.position = c(0.98, 0.98), legend.justification = c(1, 1), legend.background = element_rect(fill = NA))
  }
  stopifnot(nrow(DE) == 12, DE[panel == "D" & vfa == "Propionate" & n_genomes == 366, n_called] == 35)
  Dd <- DE[panel == "D"]; Ed <- DE[panel == "E"]
  cD <- setNames(c("#949494", "#60BBA0"), unique(Dd$group)); cE <- setNames(c("#949494", "#60BBA0"), unique(Ed$group))
  pD <- bars(Dd, "CEMG MAGs with a complete route (%)", cD)
  pE <- bars(Ed, sprintf("Of the %d genomes (%%)", unique(Ed$n_genomes)), cE)
  stem <- "Fig6_v15_r2"; W <- 9.4; H <- 12
} else {
  ## VFA table absent: D-E drawn as labelled placeholders
  ph <- function(l) ggplot() + annotate("text", x = 0, y = 0, label = "pending final VFA table", colour = "grey40", size = 3.2) + theme_void() +
    theme(panel.border = element_rect(colour = "grey60", fill = NA, linetype = "dashed"))
  pD <- ph("D"); pE <- ph("E")
  stem <- "Fig6_v15_DEpending"; W <- 9.4; H <- 12
}
## panel tags placed manually so the two-part heatmaps keep one tag each
tagA <- function(pp, l) pp + labs(tag = paste0(l, ")"))
pA <- tagA(pA, "A"); hb$ps <- tagA(hb$ps, "B"); hc$ps <- tagA(hc$ps, "C")
pB <- (hb$ps | hb$ph) + plot_layout(widths = c(0.06, 1)); pC <- (hc$ps | hc$ph) + plot_layout(widths = c(0.06, 1))
top <- wrap_elements(full = ((pA / pC) + plot_layout(heights = c(1, 0.75)) | pB) + plot_layout(widths = c(1, 1.05)))
pD <- tagA(pD, "D"); pE <- tagA(pE, "E")
p <- top / (pD | pE) + plot_layout(heights = c(2.45, 1))
save3(p, stem, W, H, 600)
