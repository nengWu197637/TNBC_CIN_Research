library(grid)

read_plot_tsv <- function(path, required, numeric = character()) {
  data <- utils::read.delim(path, check.names = FALSE, colClasses = "character",
                            fill = FALSE, na.strings = "NA")
  if (anyDuplicated(names(data)) || !all(required %in% names(data)) || !nrow(data)) {
    stop("Check the required columns and rows in ", basename(path), call. = FALSE)
  }
  if (anyNA(data[required]) || any(!nzchar(unlist(data[required], use.names = FALSE)))) {
    stop("Missing values in required columns of ", basename(path), call. = FALSE)
  }
  for (column in numeric) {
    values <- suppressWarnings(as.numeric(data[[column]]))
    if (any(!is.finite(values))) {
      stop("Expected finite ", column, " in ", basename(path), call. = FALSE)
    }
    data[[column]] <- values
  }
  data
}

plot_args <- function(names) {
  values <- commandArgs(trailingOnly = TRUE)
  if (length(values) != length(names)) {
    stop("Usage: Rscript ", basename(plot_script), " ", paste(names, collapse = " "),
         call. = FALSE)
  }
  if (file.exists(tail(values, 1L))) stop("Output file already exists", call. = FALSE)
  setNames(values, names)
}

draw_pdf <- function(path, width, height, draw) {
  grDevices::pdf(path, width = width / 25.4, height = height / 25.4,
                 family = "Helvetica", useDingbats = FALSE)
  on.exit(grDevices::dev.off())
  grid.newpage()
  draw()
}

mm <- function(x) unit(x, "mm")
ink <- "#30373C"
text_mm <- function(label, x, y, pt = 7.5, just = "centre", col = ink, rotation = 0) {
  grid.text(label, x = mm(x), y = mm(y), just = just, rot = rotation,
            gp = gpar(fontfamily = "Helvetica", fontsize = pt, col = col))
}
line_mm <- function(x0, y0, x1, y1, col = ink, lwd = .7, lty = 1) {
  grid.segments(mm(x0), mm(y0), mm(x1), mm(y1),
                gp = gpar(col = col, lwd = lwd, lty = lty))
}
rect_mm <- function(x, y, width, height, fill, col = NA, lwd = .7) {
  grid.rect(mm(x), mm(y), width = mm(width), height = mm(height),
            gp = gpar(fill = fill, col = col, lwd = lwd))
}
points_mm <- function(x, y, colour, size = .55, pch = 16) {
  grid.points(mm(x), mm(y), pch = pch, size = mm(size),
              gp = gpar(col = colour, fill = colour))
}

scale_to <- function(values, limits, destination) {
  destination[1L] + (values - limits[1L]) / diff(limits) * diff(destination)
}

colour_by_cohort <- c(Internal12 = "#B57B58", GSE76124 = "#497F7C", GSE21653 = "#84729B")
cohort_label <- c(Internal12 = "In-house TNBC", GSE76124 = "GSE76124", GSE21653 = "GSE21653")
group_col <- c(Low = "#3B718F", High = "#BA6171")

check_p <- function(p) {
  if (any(p < 0 | p > 1)) stop("P values must be between zero and one", call. = FALSE)
}

draw_box <- function(centre, y, width, colour, fill, median_colour = colour) {
  line_mm(centre, y[1L], centre, y[5L], colour)
  line_mm(centre - width / 3, y[c(1L, 5L)], centre + width / 3, y[c(1L, 5L)], colour)
  rect_mm(centre, mean(y[c(2L, 4L)]), width, y[4L] - y[2L], fill, colour)
  line_mm(centre - width / 2, y[3L], centre + width / 2, y[3L], median_colour, 1)
}

draw_bracket <- function(x, y, p_label) {
  line_mm(x[1L], y, x[2L], y, "#66747D", .6)
  line_mm(x, y - .85, x, y, "#66747D", .6)
  text_mm(p_label, mean(x), y + 2.8, 7.5)
}

check_groups <- function(data, marker, panel_rows, stats) {
  if (anyDuplicated(data[c(marker, "patient_key")]) ||
      anyDuplicated(stats[[marker]]) ||
      !setequal(data[[marker]], panel_rows) || !setequal(stats[[marker]], panel_rows) ||
      !setequal(data$group, c("Low", "High"))) {
    stop("Check the marker groups, patient keys and statistics", call. = FALSE)
  }
  for (item in panel_rows) {
    subset <- data[data[[marker]] == item, , drop = FALSE]
    summary <- stats[stats[[marker]] == item, , drop = FALSE]
    if (sum(subset$group == "Low") != summary$nLow ||
        sum(subset$group == "High") != summary$nHigh || nrow(subset) != summary$n) {
      stop("Group counts differ from the archived test for ", item, call. = FALSE)
    }
  }
  group_by_patient <- unique(data[c("patient_key", "group")])
  if (anyDuplicated(group_by_patient$patient_key) ||
      nrow(data) != nrow(group_by_patient) * length(panel_rows)) {
    stop("Expected the same patients and group assignment for every marker", call. = FALSE)
  }
}
