# =============================================================================
# panel_cut.R -- cut the panels of a finished merged figure out of its image, one
# file per panel, so that each file is pixel-identical to the panel in the merged
# figure (same box size, which patchwork equalises within a row; a panel drawn on
# its own would get a different box). Sourced by the composite-figure scripts of
# 04_DIFFERENTIAL_METHYLATION_SVA (11, 12); needs magick.
#
# cut_panels(img, design, files, dir):
#   img     magick image of the finished figure (title on top, white background)
#   design  the patchwork design string of the figure, e.g. "AAA\nBCD\nEF#": one line
#           per grid row, one letter per panel ("#" = empty cell, a letter repeated
#           across a row = one panel spanning it)
#   files   named character vector, names = the design letters, values = file names
#           without extension
#   dir     output folder
# How: the image is split into row bands at the blank gaps (the first band is the
# title); in each row the boxes are located by their grey header strips (flat fill,
# unlike anything else in a panel) and matched left to right to the letters of that
# row of the design; the cell of a panel runs from just right of the previous box to
# just right of its own box. Each cut is trimmed to its ink and given the same white
# border; panels with the same box width (all boxes of one figure) share one canvas
# size, top-left aligned, so no file holds part of a neighbouring panel. The number of
# row bands and strips must agree with the design, otherwise the function stops.
# =============================================================================
slug <- function(x) gsub("^_|_$", "", gsub("[^a-z0-9]+", "_", tolower(x)))

ink_runs <- function(has_ink, min_gap) {                                       # start/end of runs of TRUE, runs closer than min_gap merged
  idx <- which(has_ink); brk <- which(diff(idx) > min_gap)
  data.frame(start = idx[c(1, brk + 1)], end = idx[c(brk, length(idx))])
}
longest_run <- function(v) { e <- rle(v); if (any(e$values)) max(e$lengths[e$values]) else 0L }

cut_panels <- function(img, design, files, dir, pad = 8, min_gap = 20) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  rows  <- strsplit(design, "\n", fixed = TRUE)[[1]]
  cells <- lapply(rows, function(r) { ch <- strsplit(r, "")[[1]]; unique(ch[ch != "#"]) })   # panel letters of each row, left to right
  stopifnot(setequal(unlist(cells), names(files)))
  W <- image_info(img)$width
  g <- matrix(as.integer(image_data(image_convert(img, colorspace = "gray"), "gray")[1, , ]), nrow = W)   # g[x, y]: grey level
  bands <- ink_runs(colSums(g < 250) > 0, min_gap)[-1, , drop = FALSE]         # row bands, title dropped
  stopifnot("row bands do not match the design rows" = nrow(bands) == length(rows))
  cuts <- list()
  for (r in seq_along(rows)) {
    ys <- bands$start[r]:bands$end[r]
    y_top <- ys[which(vapply(ys, function(y) longest_run(g[, y] < 150), 1L) >= 300)[1]]   # top border of the header strips of this row
    fill <- g[, y_top + 4] >= 238 & g[, y_top + 4] <= 242                       # strip fill (grey94), read just inside the border, above the strip text
    stopifnot(any(fill))
    strips <- ink_runs(fill, 5); strips <- strips[strips$end - strips$start >= 300, , drop = FALSE]
    stopifnot("strips do not match the design row" = nrow(strips) == length(cells[[r]]))
    ink_x <- range(which(rowSums(g[, ys, drop = FALSE] < 250) > 0))
    left <- c(ink_x[1], strips$end[-nrow(strips)] + 8); right <- c(left[-1] - 1, ink_x[2])
    for (k in seq_len(nrow(strips)))
      cuts[[cells[[r]][k]]] <- list(geom = sprintf("%dx%d+%d+%d", right[k] - left[k] + 1, length(ys), left[k] - 1, bands$start[r] - 1),
                                    box_w = strips$end[k] - strips$start[k] + 1)
  }
  ims <- lapply(cuts, function(ct) image_border(image_trim(image_crop(img, ct$geom)), "white", sprintf("%dx%d", pad, pad)))
  grp <- vapply(cuts, function(ct) round(ct$box_w / 20), 1)                     # same box width -> same canvas
  out <- character(0)
  for (gid in unique(grp)) {
    m <- names(cuts)[grp == gid]
    w <- max(vapply(ims[m], function(i) image_info(i)$width, 1L)); h <- max(vapply(ims[m], function(i) image_info(i)$height, 1L))
    for (k in m) {
      p <- file.path(dir, paste0(files[[k]], ".png"))
      image_write(image_extent(ims[[k]], sprintf("%dx%d", w, h), gravity = "northwest", color = "white"), p, format = "png", density = sprintf("%dx%d", FIG$res, FIG$res))
      out[k] <- p
    }
  }
  invisible(out[names(files)])
}
