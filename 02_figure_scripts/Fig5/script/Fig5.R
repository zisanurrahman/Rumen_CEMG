## Fig. 5 - Genome quality and novelty of the rumen genome catalogue.
## A) CheckM2 completeness (violin + median) and B) contamination (box) of genomes >= 80% complete in five collections;
## C) novelty composition of the 412 dereplicated genomes by quality tier (All / medium / high / near-complete);
## D) % of genomes without a species-level match (>= 95% ANI over >= 50% aligned fraction vs Hungate1000, Anderson,
##    MGnify, RUG) by quality tier (All / HQ / near-complete / complete).
## Inputs (../source_data):
##   Fig5AB_per_genome_quality.tsv        (per-genome CheckM2 quality, five collections)
##   input_RumenCEMG_412reps_master.tsv   (build_master_412.py)
##   input_novelty_per_rep_v2.tsv         (10b_novelty_rug.sh)
##   Fig5C_values.tsv, Fig5D_values.tsv   (published panel values; asserted equal below)
## Tier rules: medium-quality = not high-quality; HQ = >= 90% & <= 5%; near-complete = >= 95% & <= 5%;
## complete = completeness 100 (no contamination cut-off).
get_dir <- function() {
  a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
}
HERE <- get_dir(); FIG <- dirname(HERE); SD <- file.path(FIG, "source_data")
source(file.path(dirname(FIG), "_common", "theme.R"))

## ---------------- A-B: cross-catalogue quality ----------------
ORDER <- c("CEMG (this study)", "MGnify", "RUG (Stewart 2019)", "Anderson 2021", "Hungate1000 (isolates)")
LAB   <- c("CEMG (this study)" = "This study", "MGnify" = "MGnify", "RUG (Stewart 2019)" = "RUG\n(Stewart\n2019)",
           "Anderson 2021" = "Anderson\net al.\n2021", "Hungate1000 (isolates)" = "Hungate\n1000\n(isolates)")
CATCOL <- c("CEMG (this study)" = DARK2[1], "MGnify" = DARK2[3], "RUG (Stewart 2019)" = DARK2[5],
            "Anderson 2021" = DARK2[6], "Hungate1000 (isolates)" = DARK2[8])
q <- fread(file.path(SD, "Fig5AB_per_genome_quality.tsv"))[completeness >= 80]
q[, catalogue := factor(catalogue, levels = ORDER)]
ncat <- q[, .N, by = catalogue]; med <- q[, .(m = median(completeness)), by = catalogue]
stopifnot(identical(ncat[order(catalogue), N], c(270L, 2327L, 4236L, 2227L, 399L)))
cat("A/B n:", paste(ncat$catalogue, ncat$N, collapse = " | "), "\nmedian completeness:", paste(med$catalogue, round(med$m, 1), collapse = " | "), "\n")

thAB <- theme(axis.text.x = element_text(size = 8, lineheight = 0.9))
pA <- ggplot(q, aes(catalogue, completeness, fill = catalogue)) +
  geom_violin(width = 0.85, alpha = FILL_A, colour = NA, scale = "width", adjust = 0.8) +
  geom_segment(data = med, aes(x = as.integer(catalogue) - 0.22, xend = as.integer(catalogue) + 0.22, y = m, yend = m),
               inherit.aes = FALSE, linewidth = 0.8, colour = "black") +
  geom_text(data = ncat, aes(catalogue, y = 102.3, label = paste0("n = ", N)), inherit.aes = FALSE, size = 2.8, colour = "grey35") +
  scale_fill_manual(values = CATCOL, guide = "none") + scale_x_discrete(labels = LAB) +
  scale_y_continuous(breaks = seq(80, 100, 5)) + coord_cartesian(ylim = c(79, 103)) +
  labs(x = NULL, y = "MAG completeness (%)") + thAB
pB <- ggplot(q, aes(catalogue, contamination, fill = catalogue)) +
  geom_boxplot(width = 0.6, alpha = FILL_A, linewidth = 0.3, outlier.shape = NA, staplewidth = 0.5) +
  geom_text(data = ncat, aes(catalogue, y = 8, label = paste0("n = ", N)), inherit.aes = FALSE, size = 2.8, colour = "grey35") +
  scale_fill_manual(values = CATCOL, guide = "none") + scale_x_discrete(labels = LAB) + coord_cartesian(ylim = c(0, 8.4)) +
  labs(x = NULL, y = "Contamination (%)") + thAB

## ---------------- C-D: novelty ----------------
m <- fread(file.path(SD, "input_RumenCEMG_412reps_master.tsv"))
v <- fread(file.path(SD, "input_novelty_per_rep_v2.tsv"))[, genome_id := sub("\\.fa$", "", representative)]
m <- merge(m, v[, .(genome_id, novel_overall_af50)], by = "genome_id")
stopifnot(nrow(m) == 412)
m[, `:=`(novel  = novel_overall_af50 == "Y",
         no_sp  = grepl("s__$", trimws(gtdb_taxonomy)),
         no_gen = sapply(strsplit(gtdb_taxonomy, ";"), `[`, 6) == "g__",
         hq     = checkm2_completeness >= 90 & checkm2_contamination <= 5,
         near_c = checkm2_completeness >= 95 & checkm2_contamination <= 5,
         complete = checkm2_completeness >= 100)]
m[, cls := fifelse(!novel, "Matched a published reference",
             fifelse(no_gen, "Novel, no GTDB genus", fifelse(no_sp, "Novel, no GTDB species", "Novel, GTDB species named")))]
LV <- c("Novel, no GTDB genus", "Novel, no GTDB species", "Novel, GTDB species named", "Matched a published reference")
CLS_COL <- c(`Novel, no GTDB genus` = DARK2[6], `Novel, no GTDB species` = DARK2[1],
             `Novel, GTDB species named` = DARK2[5], `Matched a published reference` = DARK2[8])
TIERS <- c("All", "Medium-quality", "High-quality", "Near-complete")
sub_of <- list(All = rep(TRUE, 412), `Medium-quality` = !m$hq, `High-quality` = m$hq, `Near-complete` = m$near_c)
d <- rbindlist(lapply(TIERS, function(t) m[sub_of[[t]], .N, by = cls][, tier := t]))
setnames(d, "N", "n")
d[, `:=`(Ntot = sum(n), pct = 100 * n / sum(n)), by = tier]
d[, `:=`(cls = factor(cls, levels = LV), tier = factor(tier, levels = TIERS))]
setorder(d, tier, cls); d[, top := cumsum(pct), by = tier][, mid := top - pct / 2]
unm <- d[cls != "Matched a published reference", .(k = sum(n), N = Ntot[1], boundary = sum(pct)), by = tier][, `:=`(pct = 100 * k / N, x = as.integer(tier))]

## assert against the published panel values
pubC <- fread(file.path(SD, "Fig5C_values.tsv"))
chk <- merge(d[, .(tier = as.character(tier), class = as.character(cls), n)], pubC[, .(tier, class, n_pub = n)], by = c("tier", "class"), all = TRUE)
stopifnot(nrow(chk) == 16, all(chk$n == chk$n_pub))

xl <- unique(d[, .(tier, Ntot)])[order(tier)][, lab := sprintf("%s\n(n = %d)", sub("-", "-\n", tier), Ntot)]
BW <- 0.62; CALLOUT_Y <- 7
pC <- ggplot(d, aes(as.integer(tier), pct, fill = cls)) +
  geom_col(width = BW, alpha = FILL_A, colour = "white", linewidth = 0.4, position = position_stack(reverse = TRUE)) +
  geom_text(data = d[pct >= 6], aes(y = mid, label = n), size = 3.1, colour = "grey15") +
  geom_segment(data = d[cls == "Novel, no GTDB genus"], aes(x = as.integer(tier) + BW / 2, xend = as.integer(tier) + BW / 2 + 0.12, y = mid, yend = CALLOUT_Y),
               inherit.aes = FALSE, linewidth = 0.25, colour = "grey45") +
  geom_text(data = d[cls == "Novel, no GTDB genus"], aes(x = as.integer(tier) + BW / 2 + 0.15, y = CALLOUT_Y, label = n),
            inherit.aes = FALSE, hjust = 0, size = 2.9, colour = "grey30") +
  geom_line(data = unm, aes(x, boundary), inherit.aes = FALSE, linetype = "22", linewidth = 0.35, colour = "grey30") +
  geom_segment(data = unm, aes(x = x - BW / 2 - 0.04, xend = x + BW / 2 + 0.04, y = boundary, yend = boundary), inherit.aes = FALSE, linewidth = 0.6, colour = "grey20") +
  geom_text(data = unm, aes(x, boundary + 4.6, label = sprintf("%.1f%%", pct)), inherit.aes = FALSE, size = 3.2, fontface = "bold", colour = "grey15") +
  scale_fill_manual(values = CLS_COL, breaks = rev(LV)) + guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
  scale_x_continuous(breaks = xl$tier |> as.integer(), labels = xl$lab) + scale_y_continuous(breaks = seq(0, 100, 25), expand = expansion(0)) +
  coord_cartesian(xlim = c(0.5, 4.75), ylim = c(0, 100), expand = FALSE) +
  labs(x = NULL, y = "Dereplicated genomes (%)") +
  theme(legend.position = "bottom", legend.justification = "left", legend.location = "plot",
        legend.margin = margin(0, 0, 0, -20), legend.spacing.x = unit(2, "pt"), legend.text = element_text(size = 8, margin = margin(l = 2, r = 3)),
        legend.key.size = unit(8, "pt"), axis.text.x = element_text(size = 8.5))

## D
E <- list(All = m, hq = m[hq == TRUE], near = m[near_c == TRUE], complete = m[complete == TRUE])
Ed <- data.table(tier_key = names(E), n = sapply(E, nrow), k = sapply(E, function(x) sum(x$novel)),
                 lab = c("All", "High-\nquality\n≥ 90%", "Near-\ncomplete\n≥ 95%", "Complete\n100%"))
Ed[, `:=`(pct = 100 * k / n, xlab = factor(sprintf("%s\n(n = %d)", lab, n), levels = sprintf("%s\n(n = %d)", lab, n)))]
pubD <- fread(file.path(SD, "Fig5D_values.tsv"))
stopifnot(all(Ed$n == pubD$n_genomes), all(Ed$k == pubD$n_novel), all(abs(round(Ed$pct, 1) - pubD$pct_novel) < 1e-9))
cat("D:", paste(Ed$tier_key, sprintf("%d/%d = %.1f%%", Ed$k, Ed$n, Ed$pct), collapse = " | "), "\n")
pD <- ggplot(Ed, aes(xlab, pct, fill = xlab)) + geom_col(width = 0.62, alpha = FILL_A) +
  geom_text(aes(label = sprintf("%.1f%%", pct)), vjust = -0.55, size = 3.2, fontface = "bold", colour = "grey15") +
  scale_fill_manual(values = setNames(colorRampPalette(c("#CDE9DD", DARK2[1]))(4), levels(Ed$xlab)), guide = "none") +
  scale_y_continuous(limits = c(0, 92), expand = expansion(c(0, 0.05))) +
  labs(x = NULL, y = "Novel vs published rumen\ncollections (%)") + theme(axis.text.x = element_text(size = 8.5))

## larger text (matches Fig 4: titles 10.5, tick text 9 / 8-8.5 for multi-line labels, legend 9)
bigger <- theme(axis.title = element_text(size = 10.5, face = "bold"),
                axis.text.y = element_text(size = 9, colour = "black"))
pA <- pA + bigger; pB <- pB + bigger; pC <- pC + bigger; pD <- pD + bigger
p <- (pA | pB) / (pC | pD) + tagz
save_fig(p, FIG, "Fig5", 7.2, 7.0)
