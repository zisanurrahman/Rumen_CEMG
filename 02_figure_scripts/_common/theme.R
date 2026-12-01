## Shared figure style:
##   theme_bw, no grid, black panel border, Helvetica, bold axis titles, legend on top,
##   Dark2 colours at alpha 0.7 (CEMG green #1B9E77, RF orange #D95F02, shared grey #666666),
##   panel tags "A)" regular 16 pt, 600 dpi LZW TIFF on white (no alpha) + 200 dpi PNG preview + vector PDF.
## Usage (from a figure folder's script/):  source(file.path(ROOT, "_common", "theme.R"))
suppressMessages({library(ggplot2); library(patchwork); library(data.table)})

COL    <- c(CEMG = "#1B9E77", Shared = "#666666", RF = "#D95F02")
DARK2  <- c("#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E", "#E6AB02", "#A6761D", "#666666")
FILL_A <- 0.7

th <- theme_bw(base_size = 8.5, base_family = "Helvetica") +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(colour = "black", linewidth = 0.6),
        axis.title = element_text(face = "bold"),
        axis.text = element_text(colour = "black"),
        legend.position = "top", legend.title = element_blank(),
        legend.key.size = unit(0.35, "cm"),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(2, "pt"),
        legend.background = element_rect(fill = "white", colour = NA),
        plot.background = element_rect(fill = "white", colour = NA),
        plot.tag = element_text(size = 16, face = "plain", family = "Helvetica"),
        strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 8.5))
theme_set(th)

tagz <- plot_annotation(tag_levels = "A", tag_suffix = ")",
                        theme = theme(plot.background = element_rect(fill = "white", colour = NA)))

pfmt <- function(p) ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p))

## Save one figure: <dir>/<stem>.tiff (600 dpi, LZW, white, no alpha), .png (200 dpi), .pdf (vector, Helvetica)
save_fig <- function(p, dir, stem, w, h) {
  ggsave(file.path(dir, paste0(stem, ".tiff")), p, width = w, height = h, dpi = 600,
         compression = "lzw", device = ragg::agg_tiff, bg = "white")
  ggsave(file.path(dir, paste0(stem, ".png")), p, width = w, height = h, dpi = 200,
         device = ragg::agg_png, bg = "white")
  qpdf <- function(filename, width, height, ...)
    grDevices::quartz(type = "pdf", file = filename, width = width, height = height, family = "Helvetica", bg = "white")
  ggsave(file.path(dir, paste0(stem, ".pdf")), p, width = w, height = h, device = qpdf)
  cat("saved", file.path(dir, stem), "(tiff 600 dpi / png 200 dpi / pdf)\n")
}

## Paired CEMG-vs-RF per-cow plot (grey cow lines, dashed median line)
paired_plot <- function(d, ylab, ptxt) {   # d: cow, CEMG, RF
  dl <- melt(as.data.table(d), id.vars = "cow", measure.vars = c("CEMG", "RF"), variable.name = "grp", value.name = "n")
  md <- dl[, .(n = median(n)), by = grp]
  ggplot(dl, aes(grp, n)) +
    geom_line(aes(group = cow), colour = "grey65", linewidth = 0.6) +
    geom_line(data = md, aes(group = 1), linetype = "dashed", linewidth = 1, colour = "black") +
    geom_point(aes(fill = grp), shape = 21, size = 2.4, colour = "white", stroke = 0.4, alpha = 0.85) +
    scale_fill_manual(values = COL, guide = "none") +
    annotate("text", x = Inf, y = Inf, label = ptxt, hjust = 1.05, vjust = 1.6, fontface = "italic", colour = "grey35", size = 2.7) +
    scale_y_continuous(expand = expansion(mult = c(0.06, 0.16))) + labs(x = NULL, y = ylab)
}

## Per-cow stacked CEMG-only / shared / RF-only bars
stack_plot <- function(d, ylab) {   # d: cow, CEMG_only, shared, RF_only
  dl <- melt(as.data.table(d), id.vars = "cow", measure.vars = c("RF_only", "shared", "CEMG_only"), variable.name = "cls", value.name = "n")
  dl[, cls := factor(c(RF_only = "RF", shared = "Shared", CEMG_only = "CEMG")[as.character(cls)], levels = c("CEMG", "Shared", "RF"))]
  ggplot(dl, aes(cow, n, fill = cls)) + geom_col(width = 0.82, alpha = FILL_A) +
    scale_fill_manual(values = COL, breaks = c("CEMG", "Shared", "RF")) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.04))) + labs(x = NULL, y = ylab)
}

## Enlarged-text convention (Figs 4-7 and supplementary figures): titles 10.5, ticks 9, legend 9.
th_big <- theme(axis.title = element_text(size = 10.5, face = "bold"),
                axis.text = element_text(size = 9, colour = "black"),
                legend.text = element_text(size = 9), strip.text = element_text(size = 9, face = "bold"))
wsr <- function(p) paste("Wilcoxon signed-rank", pfmt(p))
