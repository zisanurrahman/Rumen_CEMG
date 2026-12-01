# CEMG manuscript - analysis and figure scripts

Figure numbers follow the submitted manuscript (Figs 1-7, Figs S1-S8).

- `01_analysis_pipeline/` - the full analysis pipeline (Supplementary Code S1), from host read removal to the virome.
  Start with its own README.
- `02_figure_scripts/` - one folder per figure, each with `script/` (R) and `source_data/` (all files the script reads).
  Shared plotting style: `_common/theme.R`.

To redraw a figure: `Rscript 02_figure_scripts/FigS8/script/FigS8.R`. Output (TIFF 600 dpi, PNG, PDF) is written next
to `script/`. Fig 1 is an HTML layout rendered with headless Chrome: `bash 02_figure_scripts/Fig1/script/render_fig1.sh`.

| Figure | Script |
|---|---|
| Fig. 1 | Fig1/script/render_fig1.sh |
| Fig. 2 | Fig2/script/Fig2.R |
| Fig. 3 | Fig3/script/Fig3.R |
| Fig. 4 | Fig4/script/Fig4.R |
| Fig. 5 | Fig5/script/Fig5.R |
| Fig. 6 | Fig6/script/Fig6.R |
| Fig. 7 | Fig7/script/Fig7.R |
| Fig. S1 | FigS1/script/FigS1.R |
| Fig. S2 | FigS2/script/FigS2.R |
| Fig. S3 | FigS3/script/FigS3.R |
| Fig. S4 | FigS4/script/FigS4.R |
| Fig. S5 | FigS5/script/FigS5.R |
| Fig. S6 | FigS6/script/FigS6.R |
| Fig. S7 | FigS7/script/FigS7.R |
| Fig. S8 | FigS8/script/FigS8.R |

Software versions are listed in `01_analysis_pipeline/environment/software_versions.tsv`. The figure scripts use R with
ggplot2, patchwork, data.table and ragg.

## License
MIT (see `LICENSE`). The patched DRAM file (`01_analysis_pipeline/05_functional_annotation/annotate_bins_dram150_patched.py`) is derived from DRAM and remains under the DRAM license.
