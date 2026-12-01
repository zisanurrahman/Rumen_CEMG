## Fig. S3: per-medium read classification (Kraken2, public rumen DB of the four public collections), mean across cows;
## the two FAA cultures (FAA, FAA_b = FAA-2) pooled as "FAA"; dashed line = mean of the 9 RF libraries.
## Input: ../source_data/classification_rates.tsv (sample, type, % classified; 98 CEMG + 9 RF; no header).
args <- commandArgs(FALSE); me <- normalizePath(sub("--file=", "", args[grep("--file=", args)]))
HERE <- dirname(me); FIGDIR <- dirname(HERE); SD <- file.path(FIGDIR, "source_data")
source(file.path(dirname(FIGDIR), "_common", "theme.R"))
d <- fread(file.path(SD, "classification_rates.tsv"), header = FALSE, col.names = c("sample", "type", "pct"))
stopifnot(nrow(d) == 107, sum(d$type == "CEMG") == 98)
c <- d[type == "CEMG"][, medium := sub("^C[0-9]+_", "", sample)][, medium := sub("^FAA_b$", "FAA", medium)]
m <- c[, .(pct = mean(pct)), by = medium][order(pct)]
rf <- mean(d[type == "RF"]$pct)
LBL <- c(M9_cellulose = "M9-cellulose", M9_inulin = "M9-inulin", M9_xylan = "M9-xylan")
m[, lab := ifelse(medium %in% names(LBL), LBL[medium], medium)]
m[, lab := factor(lab, levels = lab)]
m[, cls := factor(ifelse(grepl("^M9", medium), "Minimal fiber media", "Complex (rich) media"), levels = c("Complex (rich) media", "Minimal fiber media"))]
p <- ggplot(m, aes(pct, lab, fill = cls)) + geom_col(width = 0.72, alpha = FILL_A) +
  geom_vline(xintercept = rf, linetype = "dashed", colour = "#7570B3", linewidth = 0.7) +
  annotate("text", x = rf - 1, y = 0.75, label = sprintf("RF mean %.0f%%", rf), hjust = 1, colour = "#7570B3", size = 3.2) +
  scale_fill_manual(values = c("Complex (rich) media" = COL[["CEMG"]], "Minimal fiber media" = COL[["RF"]])) +
  scale_x_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.035))) +
  labs(x = "Reads classified against the\npublic rumen database (%)", y = NULL) + th_big +
  theme(legend.position = "inside", legend.position.inside = c(0.98, 0.03), legend.justification = c(1, 0))
save_fig(p, FIGDIR, "FigS3", 4.6, 4.2)
print(m[, .(medium, pct = round(pct, 1))]); cat("RF mean", round(rf, 2), "\n")
