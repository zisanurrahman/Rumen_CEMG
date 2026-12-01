# =============================================================================
# Fig. 6: genome-resolved hydrogen metabolism, media-selective recovery of
# fiber-degrading lineages, and VFA production capacity.
# Values from ../source_data:
#   A  Fig6A_values.tsv      17 GTDB genera with >= 4 hydrogenase-carrying CEMG genomes (HydDB)
#   B  Fig6B_families.tsv    22 CAZyme families (Table S8 def. 2, >= 20 carriers), 11 media incl. FAA-2;
#                               * enriched / dagger depleted on M9 (Fisher, BH q < 0.05)
#   C  Fig6C_taxa.tsv        9 GTDB families (>= 10 fiber-guild genomes)
#   D-E Fig6DE_values.tsv route-based VFA calls (rule r2) and FBA grades
# Run: Rscript Fig6.R   (from anywhere; paths resolve relative to this file)
# =============================================================================
args <- commandArgs(trailingOnly = FALSE)
HERE <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
FIGDIR <- dirname(HERE); ROOT <- dirname(FIGDIR); SD <- file.path(FIGDIR, "source_data")
source(file.path(ROOT, "_common", "theme.R"))
suppressPackageStartupMessages({ library(cowplot); library(RColorBrewer) })

DK <- c(CEMG = "#1B9E77", RF = "#D95F02", purple = "#7570B3", pink = "#E7298A",
        green2 = "#66A61E", gold = "#E6AB02", brown = "#A6761D", shared = "#666666")

# ---- one theme for all five panels ------------------------------
TX <- 9; TY <- 9; TT <- 10.5; TL <- 8.5 
TS <- 2.9   # in-panel text
base <- function() th + theme(
  axis.title = element_text(size = TT, face = "bold", colour = "black"),
  axis.text.x = element_text(size = TX), axis.text.y = element_text(size = TY),
  legend.text = element_text(size = TL), legend.key.size = unit(8.5, "pt"),
  legend.key = element_blank(), legend.background = element_blank(),
  legend.margin = margin(0, 0, 0, 0), plot.margin = margin(22, 6, 4, 4))
inside <- function(pos, just) theme(legend.position = "inside", legend.position.inside = pos, legend.justification = just)

# ---- layout geometry (inches): 16 units x 0.45 in = 7.2 in ------------------
U <- 0.45; W_R <- 3.55; W_L <- 16 * U - W_R; W_DE <- 8 * U   # B column widened so its square tiles fill the A + C height
H_A <- 3.5; H_C <- 3.0; H_B <- H_A + H_C; H_DE <- 2.5

# =============================================================================
# A: hydrogenase classes by genus
# =============================================================================
A <- fread(file.path(SD, "Fig6A_values.tsv"))
stopifnot(nrow(A) == 17, all(A$carriers >= 4), A[genus == "Butyrivibrio", carriers] == 11, all(A$NiFe_grp2 == 0))
HCLS <- c(FeFe = "[FeFe]", Ech_NiFe_grp4 = "[NiFe] group-4 / Ech", NiFe_grp1 = "[NiFe] group-1 (uptake)")
A[, gl := factor(gsub("_", " ", genus), levels = rev(gsub("_", " ", genus)))]
Al <- melt(A, id.vars = c("gl", "carriers"), measure.vars = names(HCLS), variable.name = "cls", value.name = "n")
Al[, cls := factor(HCLS[as.character(cls)], levels = rev(HCLS))]
At <- Al[, .(tot = sum(n)), by = .(gl, carriers)]
pA <- ggplot(Al, aes(n, gl, fill = cls)) +
  geom_col(alpha = FILL_A, width = 0.7) +
  geom_text(data = At, aes(tot, gl, label = carriers), inherit.aes = FALSE, hjust = -0.4, size = TS, colour = "grey25") +
  scale_fill_manual(values = setNames(c(DK[["brown"]], DK[["purple"]], DK[["green2"]]), unname(rev(HCLS))), breaks = unname(HCLS), name = NULL) +
  scale_x_continuous(limits = c(0, 16.5), breaks = seq(0, 16, 4), expand = expansion(c(0, 0))) +
  guides(fill = guide_legend(nrow = 1)) +
  labs(x = "Genomes carrying each\nhydrogenase class", y = NULL) + base() +
  theme(legend.position = "top", legend.justification = "right", legend.margin = margin(0, 0, 2, 0)) +
  theme(axis.text.y = element_text(size = TY, face = "italic", colour = "black"))

# =============================================================================
# B-C: media enrichment heatmaps (11 media, FAA-2 separate, M9 block first)
# =============================================================================
MED  <- c("M9_cellulose", "M9_xylan", "M9_inulin", "FAA", "FAA_b", "CBA", "PEA", "YCFAG", "BHI", "RM02", "GIFU")
MLAB <- c(M9_cellulose = "Cellulose", M9_xylan = "Xylan", M9_inulin = "Inulin", FAA_b = "FAA-2")   # the three M9 media are grouped under an "M9 +" bracket
mlab <- function(m) ifelse(m %in% names(MLAB), MLAB[m], m)
STRIP_SZ <- 2.2; VLIM <- 2; GUT_X <- -0.15; GUT_W <- 0.95
XANG <- 45
## "M9 +" bracket under the three rotated M9 labels; tile_in = rendered tile size (in), measured from the PNG
m9_bracket <- function(tile_in) {
  w <- sapply(mlab(MED[1:3]), function(t) grid::convertWidth(grid::grobWidth(grid::textGrob(t, gp = grid::gpar(fontsize = TX, fontfamily = "Helvetica"))), "in", TRUE))
  hgt <- TX / 72; a <- XANG * pi / 180; gap <- 2.2 / 72 + 0.03          # axis.text margin + small gap
  xl <- min(1:3 - (w * cos(a) + hgt * sin(a)) / tile_in)                 # left end of the lowest-left label
  yb <- 0.5 - (gap + max(w * sin(a) + hgt * cos(a))) / tile_in           # below the longest label
  xr <- 3 - (w[3] * cos(a) + hgt * sin(a)) / tile_in + 0.5               # just past the lower end of "Inulin", clear of FAA
  XSH <- 0.6; xl <- xl + XSH; xr <- xr + XSH                          # nudged right
  list(annotate("segment", x = xl, xend = xr, y = yb, yend = yb, linewidth = 0.4, colour = "black"),
       annotate("text", x = (xl + xr) / 2, y = yb - 0.06 / tile_in, label = "M9 +", vjust = 1, size = TX / .pt, colour = "black"))
}
heat <- function(d, rowlab, key, cols, italic_rows, show_legend, tile_in) {
  ## square tiles (coord_fixed); for B the colour key is drawn inside the plot, spanning exactly the heatmap columns
  d <- copy(d); nr <- nrow(d); d[, label := factor(rowlab, levels = rev(rowlab))]
  L <- melt(d, id.vars = c("label", key), measure.vars = MED, variable.name = "medium", value.name = "e")
  L[, `:=`(mx = match(as.character(medium), MED), my = as.integer(label))]
  gut <- unique(L[, c("label", key, "my"), with = FALSE])
  grp <- gut[, .(gy = mean(my), n = .N), by = key][n >= 3]
  grp[, slab := fifelse(nchar(get(key)) > 4.5 * n, sub("^(Actino)", "\\1-\n", get(key)), get(key))]   # wrap long labels on short strips
  nm <- length(MED); FILLC <- alpha(rev(brewer.pal(9, "RdBu")), FILL_A)
  p <- ggplot(L, aes(mx, my)) +
    geom_tile(aes(fill = pmax(pmin(e, VLIM), -VLIM)), colour = "white", linewidth = 0.25, width = 1, height = 1) +
    geom_tile(data = gut, aes(x = GUT_X, y = my), fill = cols[as.character(gut[[key]])], width = GUT_W, height = 1, inherit.aes = FALSE) +
    geom_text(data = grp, aes(x = GUT_X, y = gy, label = slab), inherit.aes = FALSE, angle = 90, size = STRIP_SZ, lineheight = 0.85, fontface = "bold", colour = "white") +
    annotate("rect", xmin = 0.5, xmax = nm + 0.5, ymin = 0.5, ymax = nr + 0.5, fill = NA, colour = "grey30", linewidth = 0.4) +
    annotate("segment", x = 3.5, xend = 3.5, y = 0.5, yend = nr + 0.5, colour = "grey15", linewidth = 0.7) +
    ## genomes per row (n) printed to the right of the grid, with an italic "n" header
    annotate("text", x = nm + 0.75, y = nr:1, label = d$n, hjust = 0, size = TY / .pt, colour = "black") +
    annotate("text", x = nm + 0.75, y = nr + 0.65, label = "n", hjust = 0, vjust = 0, size = TY / .pt, fontface = "italic", colour = "black")
  ytop <- nr + 1.5
  if (show_legend) {
    KB0 <- nr + 2.6; KB1 <- KB0 + 0.55; nk <- 200
    kx <- seq(0.5, nm + 0.5, length.out = nk + 1)
    key_d <- data.table(xmin = head(kx, -1), xmax = kx[-1])[, v := -VLIM + 2 * VLIM * ((xmin + xmax) / 2 - 0.5) / nm]
    tk <- data.table(v = -2:2, lab = c("0.25×", "0.5×", "1×", "2×", "4×"))[, x := 0.5 + (v + VLIM) / (2 * VLIM) * nm]
    p <- p +
      geom_rect(data = key_d, aes(xmin = xmin, xmax = xmax, ymin = KB0, ymax = KB1, fill = v), inherit.aes = FALSE, colour = NA) +
      annotate("segment", x = tk$x, xend = tk$x, y = KB0, yend = KB0 - 0.18, linewidth = 0.3, colour = "black") +
      annotate("text", x = tk$x, y = KB0 - 0.3, label = tk$lab, vjust = 1, size = TL / .pt, colour = "black") +
      annotate("text", x = 0.5, y = KB1 + 0.3, label = 'plain("detection rate (log")[2]*")"', parse = TRUE,
               hjust = 0, vjust = 0, size = TL / .pt, colour = "black") +
      annotate("text", x = 0.5, y = KB1 + 1.15, label = "Enrichment vs medium", hjust = 0, vjust = 0, size = TL / .pt, colour = "black")
    ytop <- KB1 + 2.0
  }
  p + scale_fill_gradientn(colours = FILLC, limits = c(-VLIM, VLIM), guide = "none") +
    scale_x_continuous(breaks = seq_len(nm), labels = mlab(MED), limits = c(GUT_X - GUT_W / 2 - 0.1, nm + 1.9), expand = expansion(0), oob = scales::oob_keep) +
    scale_y_continuous(breaks = seq_len(nr), labels = levels(L$label), limits = c(0.5, ytop), expand = expansion(0), oob = scales::oob_keep) +
    m9_bracket(tile_in) +
    coord_fixed(ratio = 1, clip = "off") + labs(x = NULL, y = NULL) + base() +
    theme(axis.text.x = element_text(angle = XANG, hjust = 1, vjust = 1, size = TX, colour = "black"),
          axis.text.y = element_text(size = TY, colour = "black", face = if (italic_rows) "italic" else "plain"),
          axis.ticks = element_blank(), panel.border = element_blank(), legend.position = "none",
          plot.margin = margin(22, 4, 20, 4))
}
B <- fread(file.path(SD, "Fig6B_families.tsv"), encoding = "UTF-8", colClasses = list(character = "mark"))
stopifnot(nrow(B) == 22, sum(B$mark == "*") == 16, sum(B$mark != "*" & B$mark != "") == 2)
B[, mk := ifelse(mark == "*", "*", ifelse(mark == "", "", "†"))]
B[, guild := tools::toTitleCase(guild)]
GUILD_COL <- c(Cellulose = DK[["purple"]], Hemicellulose = DK[["gold"]], Pectin = DK[["green2"]], Starch = DK[["RF"]])
pB <- heat(B, sprintf("%s%s", B$family, B$mk), "guild", GUILD_COL, FALSE, TRUE, tile_in = 0.205)

C <- fread(file.path(SD, "Fig6C_taxa.tsv")); stopifnot(nrow(C) == 9)
PHY_COL <- c(Bacillota = DK[["purple"]], Bacteroidota = DK[["green2"]], Actinomycetota = DK[["RF"]])
pC <- heat(C, C$family, "phylum", PHY_COL, TRUE, FALSE, tile_in = 0.1765)

# =============================================================================
# D-E: VFA production routes (rule r2) and route vs FBA
# =============================================================================
DE <- fread(file.path(SD, "Fig6DE_values.tsv"))
stopifnot(nrow(DE) == 12, DE[panel == "D" & vfa == "Propionate" & n_genomes == 366, n_called] == 35,
          DE[panel == "D" & vfa == "Acetate" & n_genomes == 366, n_called] == 235, DE[panel == "D" & vfa == "Butyrate" & n_genomes == 366, n_called] == 34)
PROD <- c("Acetate", "Propionate", "Butyrate")
grouped <- function(d, ylab) {
  d <- copy(d); lv <- unique(d$group)
  d[, vfa := factor(vfa, levels = PROD)]; d[, group := factor(group, levels = lv)]
  ggplot(d, aes(vfa, pct, fill = group)) +
    geom_col(position = position_dodge(width = 0.74), width = 0.62, alpha = FILL_A) +
    scale_fill_manual(values = setNames(c(DK[["shared"]], DK[["CEMG"]]), lv), name = NULL) + guides(fill = guide_legend(ncol = 1)) +
    scale_y_continuous(limits = c(0, 104), breaks = seq(0, 100, 25), expand = expansion(c(0, 0.02))) +
    labs(x = NULL, y = ylab) + base() + inside(c(0.99, 0.99), c(1, 1))
}
pD <- grouped(DE[panel == "D"], "MAGs with a complete\npathway (%)")
pE <- grouped(DE[panel == "E"], "Percentage of genomes")

# =============================================================================
# composite (A over C on the left, tall B on the right, D | E below)
# =============================================================================
WT <- 16 * U; HT <- H_B + H_DE; XL <- W_L / WT
FIG <- ggdraw(xlim = c(0, 1), ylim = c(0, 1)) +
  draw_plot(pA, x = 0,          y = (H_DE + H_C) / HT, width = W_L / WT,  height = H_A / HT) +
  draw_plot(pB, x = XL,         y = H_DE / HT,         width = W_R / WT,  height = H_B / HT) +
  draw_plot(pC, x = 0,          y = H_DE / HT,         width = W_L / WT,  height = H_C / HT) +
  draw_plot(pD, x = 0,          y = 0,                 width = W_DE / WT, height = H_DE / HT) +
  draw_plot(pE, x = W_DE / WT,  y = 0,                 width = W_DE / WT, height = H_DE / HT) +
  draw_plot_label(paste0(LETTERS[1:5], ")"), size = 16, fontface = "plain", family = "Helvetica",
                  x = c(0, XL, 0, 0, W_DE / WT) + 0.005,
                  y = c(1, 1, (H_DE + H_C) / HT, H_DE / HT, H_DE / HT) - 0.002, hjust = 0, vjust = 1) +
  theme(plot.background = element_rect(fill = "white", colour = NA))
save_fig(FIG, FIGDIR, "Fig6", WT, HT)
cat(sprintf("A: %d genera; B: %d families (%d *, %d dagger); C: %d families; D/E rows: %d\n",
            nrow(A), nrow(B), sum(B$mk == "*"), sum(B$mk == "†"), nrow(C), nrow(DE)))
