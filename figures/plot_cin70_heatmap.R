#!/usr/bin/env Rscript
plot_script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))
source(file.path(dirname(plot_script), "plot_table_helpers.R"))
args <- plot_args(c("HEATMAP.tsv", "PATIENTS.tsv", "GENES.tsv", "OUTPUT.pdf"))

heatmap_numeric <- c("gene_rank", "column_rank", "z_display")
patient_numeric <- c("global_column_rank", "CIN70_integrated_z")
heatmap <- read_plot_tsv(args[[1L]], c("gene", "patient_key", "cohort", heatmap_numeric), heatmap_numeric)
patients <- read_plot_tsv(args[[2L]], c("patient_key", "cohort", "integrated_group", patient_numeric),
                           patient_numeric)
genes <- read_plot_tsv(args[[3L]], c("gene", "gene_rank"), "gene_rank")
genes <- genes[order(genes$gene_rank), , drop = FALSE]
patients <- patients[order(patients$global_column_rank), , drop = FALSE]
n_patients <- nrow(patients)
n_genes <- nrow(genes)
groups <- c("Low", "High")
group <- patients$integrated_group
stopifnot(n_genes == 70L, setequal(group, groups),
          !is.unsorted(match(group, groups)),
          !anyDuplicated(genes$gene), !anyDuplicated(patients$patient_key),
          !anyDuplicated(heatmap[c("gene", "patient_key")]),
          nrow(heatmap) == n_genes * n_patients,
          identical(genes$gene_rank, as.numeric(seq_len(n_genes))),
          identical(patients$global_column_rank, as.numeric(seq_len(n_patients))),
          all(patients$cohort %in% names(colour_by_cohort)))
row <- match(heatmap$gene, genes$gene)
column <- match(heatmap$patient_key, patients$patient_key)
stopifnot(!anyNA(row), !anyNA(column), all(row == heatmap$gene_rank),
          all(column == heatmap$column_rank), all(heatmap$cohort == patients$cohort[column]))

gene_palette <- grDevices::colorRampPalette(c("#426A8B", "#9EB7C9", "#F7F6F3", "#D6A598", "#AD675A"))(601)
cin_palette <- grDevices::colorRampPalette(c("#67439D", "#B19AD3", "#FBFAF6", "#F4C260", "#D88B0E"))(601)
group_palette <- c(Low = "#496E80", High = "#AF7567")
colour_lookup <- function(z, colours) {
  colours[1L + round((pmax(-3, pmin(3, z)) + 3) * 100)]
}
legend_colourbar <- function(title, palette, y) {
  bins <- 240L
  height <- 20
  dy <- height / bins
  rect_mm(160, y + (seq_len(bins) - .5) * dy, 1.8, dy + .004,
          colour_lookup(seq(-3, 3, length.out = bins), palette))
  ticks <- c(-3, 0, 3)
  tick_y <- y + height * (ticks + 3) / 6
  line_mm(160.9, tick_y, 161.45, tick_y, "#8A949A", .5)
  text_mm(ticks, 161.95, tick_y, 5.7, "left")
  text_mm(title, 159, y + height + 3.5, 6.1, "left")
}

draw_pdf(args[[4L]], 183, 153, function() {
  left <- 17
  bottom <- 4
  cell_height <- 1.95
  cell_width <- (154.3 - left) / n_patients
  top <- bottom + n_genes * cell_height
  column_x <- left + (seq_len(n_patients) - .5) * cell_width
  row_y <- top - (seq_len(n_genes) - .5) * cell_height
  rect_mm(column_x, top + 8.8, cell_width + .004, 2.4, group_palette[group])
  rect_mm(column_x, top + 5.8, cell_width + .004, 1.8, colour_by_cohort[patients$cohort])
  rect_mm(column_x, top + 3, cell_width + .004, 1.8,
          colour_lookup(patients$CIN70_integrated_z, cin_palette))
  text_mm(c("Group", "Source", "CIN70"), left - 1.25, top + c(8.8, 5.8, 3), 5.7, "right")
  for (label in groups) {
    text_mm(paste0("CIN-", tolower(label)), mean(column_x[group == label]), top + 8.8,
            6.3, col = "#FFFFFF")
  }
  rect_mm(column_x[column], row_y[row], cell_width + .004, cell_height + .004,
          colour_lookup(heatmap$z_display, gene_palette))
  text_mm(genes$gene, left - 1.25, row_y, 5.5, "right")
  boundary <- left + sum(group == "Low") * cell_width
  line_mm(boundary, bottom, boundary, top + 10, "#FFFFFF", .75)
  text_mm("Source", 159, 109.5, 6.5, "left")
  observed <- names(colour_by_cohort)[names(colour_by_cohort) %in% patients$cohort]
  legend_y <- 105.3 - (seq_along(observed) - 1) * 4.2
  rect_mm(160, legend_y, 2.1, 1.65, colour_by_cohort[observed])
  text_mm(cohort_label[observed], 162.3, legend_y, 6.1, "left")
  legend_colourbar("Gene score", gene_palette, 66)
  legend_colourbar("CIN70 score", cin_palette, 36)
})
