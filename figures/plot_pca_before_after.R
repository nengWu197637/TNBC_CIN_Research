#!/usr/bin/env Rscript
plot_script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))
source(file.path(dirname(plot_script), "plot_table_helpers.R"))
args <- plot_args(c("COORDINATES.tsv", "AXES.tsv", "OUTPUT.pdf"))

coordinate_fields <- c("stage", "patient_key", "cohort", "PC1", "PC2")
axis_fields <- c("n", "xmin", "xmax", "ymin", "ymax", "PC1_var", "PC2_var")
coordinates <- read_plot_tsv(args[[1L]], coordinate_fields, c("PC1", "PC2"))
axes <- read_plot_tsv(args[[2L]], c("stage", axis_fields), axis_fields)
stages <- c("Original", "ComBat")
heads <- c("Before", "After")
coordinates <- coordinates[coordinates$stage %in% stages, , drop = FALSE]
axes <- unique(axes[axes$stage %in% stages, c("stage", axis_fields), drop = FALSE])
pal <- c(Internal12 = "#B07A43", GSE76124 = "#2D655D", GSE21653 = "#765D89")
symbols <- c(Internal12 = 17L, GSE76124 = 16L, GSE21653 = 15L)
stopifnot(setequal(coordinates$stage, stages), setequal(axes$stage, stages),
          !anyDuplicated(coordinates[c("stage", "patient_key")]), !anyDuplicated(axes$stage),
          all(coordinates$cohort %in% names(pal)), all(axes$xmax > axes$xmin),
          all(axes$ymax > axes$ymin), all(axes$PC1_var > 0 & axes$PC1_var <= 1),
          all(axes$PC2_var > 0 & axes$PC2_var <= 1))
before <- coordinates[coordinates$stage == "Original", c("patient_key", "cohort")]
after <- coordinates[coordinates$stage == "ComBat", c("patient_key", "cohort")]
stopifnot(setequal(before$patient_key, after$patient_key),
          identical(before$cohort, after$cohort[match(before$patient_key, after$patient_key)]))
counts <- table(factor(before$cohort, levels = names(pal)))
for (stage in stages) {
  d <- coordinates[coordinates$stage == stage, , drop = FALSE]
  a <- axes[axes$stage == stage, , drop = FALSE]
  stopifnot(nrow(d) == a$n, all(d$PC1 >= a$xmin & d$PC1 <= a$xmax),
            all(d$PC2 >= a$ymin & d$PC2 <= a$ymax))
}

draw_pdf(args[[3L]], 130, 64, function() {
  legend_x <- c(7, 50, 90)
  used <- which(counts > 0)
  for (i in used) {
    label <- sprintf("%s (n = %d)", cohort_label[[i]], counts[[i]])
    line_mm(legend_x[i] - 1.5, 56, legend_x[i] + 1.5, 56, pal[[i]])
    points_mm(legend_x[i], 56, pal[[i]], 1, symbols[[i]])
    text_mm(label, legend_x[i] + 3.2, 56, 8.0, "left")
  }
  for (i in seq_along(stages)) {
    d <- coordinates[coordinates$stage == stages[i], , drop = FALSE]
    a <- axes[axes$stage == stages[i], , drop = FALSE]
    xland <- c(16, 62) + (i - 1L) * 65
    yland <- c(12.5, 45.5)
    xlim <- c(a$xmin, a$xmax)
    ylim <- c(a$ymin, a$ymax)
    xpos <- function(x) scale_to(x, xlim, xland)
    ypos <- function(y) scale_to(y, ylim, yland)
    xticks <- pretty(xlim, 4)
    yticks <- pretty(ylim, 4)
    xticks <- xticks[xticks >= xlim[1] & xticks <= xlim[2]]
    yticks <- yticks[yticks >= ylim[1] & yticks <= ylim[2]]
    if (xlim[1] <= 0 && xlim[2] >= 0) line_mm(xpos(0), yland[1], xpos(0), yland[2], "#DCE4E7", .6, 2)
    if (ylim[1] <= 0 && ylim[2] >= 0) line_mm(xland[1], ypos(0), xland[2], ypos(0), "#DCE4E7", .6, 2)
    line_mm(xland[1], yland[1], xland[2], yland[1])
    line_mm(xland[1], yland[1], xland[1], yland[2])
    line_mm(xpos(xticks), yland[1], xpos(xticks), yland[1] - .8)
    line_mm(xland[1] - .8, ypos(yticks), xland[1], ypos(yticks))
    text_mm(xticks, xpos(xticks), yland[1] - 3, 7.6)
    text_mm(yticks, xland[1] - 1.6, ypos(yticks), 7.6, "right")
    for (cohort in rev(names(pal))) {
      p <- d[d$cohort == cohort, , drop = FALSE]
      if (nrow(p)) points_mm(xpos(p$PC1), ypos(p$PC2), pal[[cohort]],
                             if (cohort == "Internal12") 1.0 else .64, symbols[[cohort]])
    }
    middle <- mean(xland)
    text_mm(sprintf("PC1 (%.1f%%)", 100 * a$PC1_var), middle, 3.4, 8.4)
    text_mm(sprintf("PC2 (%.1f%%)", 100 * a$PC2_var), xland[1] - 11, mean(yland), 8.4, rotation = 90)
    line_mm(xland[1], 49.2, middle - 7.5, 49.2, "#A9B1B7", .5)
    line_mm(middle + 7.5, 49.2, xland[2], 49.2, "#A9B1B7", .5)
    text_mm(heads[i], middle, 49.2, 8.4)
  }
})
