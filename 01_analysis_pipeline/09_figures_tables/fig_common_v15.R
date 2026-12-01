Sys.getenv_expand <- function(s) { for (v in regmatches(s, gregexpr("\\$\\{[A-Z_]+\\}", s))[[1]]) s <- sub(v, Sys.getenv(gsub("[${}]", "", v)), s, fixed = TRUE); s }
## Shared plotting style (as fig_common.R, reading the later tables directory)
## (ggplot2; Dark2 colours at alpha 0.7 render as #60BBA0 / #E48F4E / #949494; boxed panels, no grid; "A)" panel tags).
suppressMessages({library(ggplot2); library(patchwork); library(data.table)})
RC  <- path.expand(path.expand(Sys.getenv_expand("${ANALYSIS_DIR}")))
RV  <- file.path(RC, "Revision_2026-11-18"); TB <- file.path(RV, "tables"); FG <- file.path(RV, "figures")
COL <- c(CEMG = "#1B9E77", Shared = "#666666", RF = "#D95F02")
FILL_A <- 0.7
th <- theme_bw(base_size = 8.5, base_family = "Helvetica") +
  theme(panel.grid = element_blank(), panel.border = element_rect(colour = "black", linewidth = 0.6),
        axis.title = element_text(face = "bold"), axis.text = element_text(colour = "black"),
        legend.position = "top", legend.title = element_blank(), legend.key.size = unit(0.35, "cm"),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(2, "pt"),
        plot.tag = element_text(size = 16, face = "plain"), strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 8.5))
tagz <- plot_annotation(tag_levels = "A", tag_suffix = ")")
save3 <- function(p, stem, w, h, dpi) {
  ggsave(file.path(FG, paste0(stem, ".tiff")), p, width = w, height = h, dpi = dpi, compression = "lzw", device = ragg::agg_tiff)
  qpdf <- function(filename, width, height, ...) grDevices::quartz(type = "pdf", file = filename, width = width, height = height, family = "Helvetica")
  ggsave(file.path(FG, paste0(stem, ".pdf")),  p, width = w, height = h, device = qpdf)
  ggsave(file.path(FG, paste0(stem, ".png")),  p, width = w, height = h, dpi = 300, device = ragg::agg_png)
  cat("saved", stem, "\n")
}
pfmt <- function(p) ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p))
paired_plot <- function(d, ylab, ptxt) {   # d: cow, CEMG, RF
  dl <- melt(as.data.table(d), id.vars = "cow", measure.vars = c("CEMG", "RF"), variable.name = "grp", value.name = "n")
  md <- dl[, .(n = median(n)), by = grp]
  ggplot(dl, aes(grp, n)) +
    geom_line(aes(group = cow), colour = "grey65", linewidth = 0.6) +
    geom_line(data = md, aes(group = 1), linetype = "dashed", linewidth = 1, colour = "black") +
    geom_point(aes(fill = grp), shape = 21, size = 2.4, colour = "white", stroke = 0.4, alpha = 0.85) +
    scale_fill_manual(values = COL, guide = "none") +
    annotate("text", x = Inf, y = Inf, label = ptxt, hjust = 1.05, vjust = 1.6, fontface = "italic", colour = "grey35", size = 2.7) +
    scale_y_continuous(expand = expansion(mult = c(0.06, 0.16))) + labs(x = NULL, y = ylab) + th
}
stack_plot <- function(d, ylab) {   # d: cow, CEMG_only, shared, RF_only
  dl <- melt(as.data.table(d), id.vars = "cow", measure.vars = c("RF_only", "shared", "CEMG_only"), variable.name = "cls", value.name = "n")
  dl[, cls := factor(c(RF_only = "RF", shared = "Shared", CEMG_only = "CEMG")[as.character(cls)], levels = c("CEMG", "Shared", "RF"))]
  ggplot(dl, aes(cow, n, fill = cls)) + geom_col(width = 0.82, alpha = FILL_A, position = position_stack(reverse = FALSE)) +
    scale_fill_manual(values = COL, breaks = c("CEMG", "Shared", "RF")) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.04))) + labs(x = NULL, y = ylab) + th
}
