#' Draw any spaclone figure
#'
#' Calls a `spaclone.pl` function (matplotlib), saves its figure as a PNG and shows it on the R graphics device, or
#' returns the file or a raster image.
#'
#' @param fun Name of a `spaclone.pl` function (`"hotspot_atlas"`, `"csr_map"`, `"trust_report"`,
#'   `"spatial_records"`, ...; see `names(spc$pl)`) or a Python callable that returns a matplotlib Figure or Axes.
#' @param ... Arguments of the plotting function: unnamed ones are passed by position (results of this package and
#'   data frames are converted), named ones by name.
#' @param file PNG file to write (default: a temporary file).
#' @param dpi Resolution of the PNG. `NULL`: on the device, the resolution at which the figure fills the device
#'   (so it is drawn without resampling; enlarge the device for more detail); in a file or raster, the figure's own
#'   (e.g. 200 for `hotspot_atlas`).
#' @param output `"device"` draws the image on the current R graphics device and returns the file invisibly; `"file"`
#'   only writes the file and returns its path; `"raster"` returns the image as a raster for further R graphics.
#' @param bbox `"auto"` keeps the size of figures the function lays out itself and crops plots drawn on a single
#'   Axes; `"tight"` always crops to the drawn content; `"figure"` never crops.
#' @return The PNG path (`"device"`: invisibly; `"file"`), or a raster (`"raster"`).
#' @seealso [plot_hotspot_atlas()], [plot_csr_map()], [plot_lineage_tree()], [plot_csr_flow()], [plot_clone_map()],
#'   [plot_clone_state_map()]
#' @examplesIf spaclone_available()
#' sa <- spc$sim$synthetic_chip(rng = 0)
#' plot_spaclone("spatial_records", sa, color = "truth", size = 2)
#' png_file <- plot_spaclone("clone_map", sa$air, n_top = 3, output = "file")
#' file.exists(png_file)
#' @export
plot_spaclone <- function(fun, ..., file = NULL, dpi = NULL, output = c("device", "file", "raster"),
                          bbox = c("auto", "tight", "figure")) {
  output <- match.arg(output)
  bbox <- match.arg(bbox)
  .require_spaclone()
  if (is.character(fun)) {
    if (length(fun) != 1L) stop("fun must be one function name", call. = FALSE)
    fn <- .glue()$attr(.glue()$attr(spc, "pl"), fun)
    if (.is_none(fn)) stop("spaclone.pl has no function '", fun, "'", call. = FALSE)
  } else if (.is_py(fun)) {
    fn <- fun
  } else {
    stop("fun must be the name of a spaclone.pl function or a Python callable", call. = FALSE)
  }
  dots <- list(...)
  nm <- names(dots)
  if (is.null(nm)) nm <- rep("", length(dots))
  args <- unname(lapply(dots[!nzchar(nm)], .to_py))
  kwargs <- .kwargs(dots[nzchar(nm)])
  path <- if (is.null(file)) tempfile("spaclone-", fileext = ".png") else path.expand(file)
  target <- NULL
  if (output == "device" && is.null(dpi)) {
    # render at the device's own resolution, so that the image is drawn without resampling
    px <- tryCatch(grDevices::dev.size("px"), error = function(e) NULL)
    if (length(px) == 2L && all(is.finite(px) & px > 0)) target <- as.list(as.numeric(px))
  }
  info <- .glue(TRUE)$render(fn, args, kwargs, path, dpi, bbox, target)
  .py_warnings()
  switch(output,
    file = path,
    raster = .read_raster(path),
    device = {
      .draw_png(path, info$background)
      invisible(path)
    }
  )
}

#' Flagship figures
#'
#' Shortcuts of [plot_spaclone()] for the main figures:
#' * `plot_hotspot_atlas()`: CSR and SHM hotspots of the section with zooms on the regions where they overlap and the
#'   transcriptome around each (`spaclone.pl.hotspot_atlas`);
#' * `plot_csr_map()`: where each isotype sits along the IgH locus order, and the switches clones show
#'   (`spaclone.pl.csr_map`);
#' * `plot_lineage_tree()`: one germline-rooted lineage tree next to the tissue (`spaclone.pl.lineage_tree`);
#' * `plot_csr_flow()`: the flow of the CSR transition chain on the tissue (`spaclone.pl.csr_flow`);
#' * `plot_clone_map()`: the largest (or chosen) clones on the tissue, linked by their minimum spanning tree
#'   (`spaclone.pl.clone_map`);
#' * `plot_clone_state_map()`: the tissue coloured by Threadfin clone states (`spaclone.pl.clone_state_map`).
#'
#' @param x A result: [hotspot_workflow()] for `plot_hotspot_atlas()` and `plot_csr_map()`; [lineage_workflow()] for
#'   `plot_lineage_tree()`; [csr_dynamics()] (or a Python `TransitionModel`) for `plot_csr_flow()`; a `SpatialAIR`,
#'   a [hotspot_workflow()] result or a records table for `plot_clone_map()`; [threadfin_spatial()] for
#'   `plot_clone_state_map()`.
#' @param tree_id Tree to draw (`x$drawn$tree_id`); default the first drawn tree of `grouping`.
#' @param grouping `"exact"` (clones) or `"related"` (groups of related clones).
#' @param clones Clone ids to draw; default the `n_top` largest.
#' @param ... Further arguments of the Python plotting function (e.g. `style = "light"`, `dpi`, `figsize`).
#' @inheritParams plot_spaclone
#' @return As [plot_spaclone()].
#' @examplesIf spaclone_available()
#' sa <- spc$sim$synthetic_chip(rng = 0)
#' hot <- hotspot_workflow(sa)
#' plot_csr_map(hot)
#' plot_clone_map(sa, n_top = 3)
#' plot_csr_flow(csr_dynamics(hot, states = "isotype"))
#' @name flagship_plots
NULL

#' @rdname flagship_plots
#' @export
plot_hotspot_atlas <- function(x, ..., file = NULL, dpi = NULL, output = c("device", "file", "raster")) {
  plot_spaclone("hotspot_atlas", x, ..., file = file, dpi = dpi, output = output)
}

#' @rdname flagship_plots
#' @export
plot_csr_map <- function(x, ..., file = NULL, dpi = NULL, output = c("device", "file", "raster")) {
  plot_spaclone("csr_map", x, ..., file = file, dpi = dpi, output = output)
}

#' @rdname flagship_plots
#' @export
plot_lineage_tree <- function(x, tree_id = NULL, grouping = "exact", ..., file = NULL, dpi = NULL,
                              output = c("device", "file", "raster")) {
  if (is.null(tree_id)) {
    drawn <- .frame(.py_method(.to_py(x), "drawn", grouping))
    if (is.null(drawn) || !nrow(drawn)) stop("no lineage tree of grouping '", grouping, "' was drawn", call. = FALSE)
    tree_id <- drawn$tree_id[[1]]
  }
  plot_spaclone("lineage_tree", x, as.character(tree_id), grouping = grouping, ..., file = file, dpi = dpi,
                output = output)
}

#' @rdname flagship_plots
#' @export
plot_csr_flow <- function(x, ..., file = NULL, dpi = NULL, output = c("device", "file", "raster")) {
  model <- if (inherits(x, "spaclone_csr_dynamics")) .py_get(py_object(x), "model") else .to_py(x)
  plot_spaclone("csr_flow", model, ..., file = file, dpi = dpi, output = output)
}

#' @rdname flagship_plots
#' @export
plot_clone_map <- function(x, clones = NULL, ..., file = NULL, dpi = NULL, output = c("device", "file", "raster")) {
  clones <- if (is.null(clones)) NULL else as.list(as.character(clones))
  plot_spaclone("clone_map", .records_of(x), clones, ..., file = file, dpi = dpi, output = output)
}

#' @rdname flagship_plots
#' @export
plot_clone_state_map <- function(x, ..., file = NULL, dpi = NULL, output = c("device", "file", "raster")) {
  plot_spaclone("clone_state_map", x, ..., file = file, dpi = dpi, output = output)
}

.read_raster <- function(path) {
  if (requireNamespace("png", quietly = TRUE)) {
    return(png::readPNG(path, native = TRUE))
  }
  grDevices::as.raster(reticulate::py_to_r(.glue()$read_png(path)), max = 255)
}

.draw_png <- function(path, background = "white") {
  img <- .read_raster(path)
  grid::grid.newpage()
  grid::grid.rect(gp = grid::gpar(fill = background, col = NA))
  grid::grid.raster(img, interpolate = TRUE)
}
