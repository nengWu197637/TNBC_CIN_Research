# Shared table input, validation and PDF canvas helpers.
read_figure_tsv <- function(path, columns, character_columns = NULL) {
  connection <- if (endsWith(path, ".gz")) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(connection))
  classes <- if (is.null(character_columns)) NA else setNames(rep("character", length(character_columns)), character_columns)
  result <- read.delim(connection, check.names = FALSE, stringsAsFactors = FALSE,
                       colClasses = classes, comment.char = "", fill = FALSE)
  if (anyDuplicated(names(result)) || !all(columns %in% names(result)) || !nrow(result)) {
    stop("Invalid table or missing required columns in ", basename(path), call. = FALSE)
  }
  result[columns]
}

require_figure <- function(condition, message) {
  if (!isTRUE(condition)) stop(message, call. = FALSE)
}

valid_hex <- function(x) is.character(x) && all(!is.na(x) & grepl("^#[0-9a-fA-F]{6}$", x))
valid_number <- function(x) is.numeric(x) && all(is.finite(x))
mm <- function(x) grid::unit(x, "mm")

write_figure_pdf <- function(path, width, height, draw) {
  if (!grepl("\\.pdf$", path, ignore.case = TRUE) || file.exists(path) || !dir.exists(dirname(path))) {
    stop("Output must be a new .pdf file in an existing directory", call. = FALSE)
  }
  stage <- tempfile(pattern = ".plot-", tmpdir = dirname(path), fileext = ".pdf")
  on.exit(unlink(stage), add = TRUE)
  grDevices::pdf(stage, width = width / 25.4, height = height / 25.4, family = "Helvetica",
                 useDingbats = FALSE, bg = "white")
  tryCatch(draw(), finally = invisible(grDevices::dev.off()))
  if (!file.rename(stage, path)) stop("Could not save the PDF", call. = FALSE)
  invisible(path)
}

label_mm <- function(label, x, y, size = 8, just = "centre", rot = 0, bold = FALSE, italic = FALSE, ink = "#262B31") {
  grid::grid.text(label, mm(x), mm(y), just = just, rot = rot,
                  gp = grid::gpar(fontsize = size, fontface = if (bold) "bold" else if (italic) "italic" else "plain",
                                  lineheight = 1, col = ink))
}

line_mm <- function(x, y, width = .25, ink = "#262B31") {
  grid::grid.lines(mm(x), mm(y), gp = grid::gpar(col = ink, lwd = width * 72 / 25.4, lineend = "butt"))
}

rect_mm <- function(left, bottom, width, height, colour, border = NA, stroke = .12) {
  grid::grid.rect(mm(left + width / 2), mm(bottom + height / 2), width = mm(width), height = mm(height),
                  gp = grid::gpar(fill = colour, col = border, lwd = stroke * 72 / 25.4))
}
