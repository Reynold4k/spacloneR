#' The Python package spaclone
#'
#' `spc` is the Python package spaclone, loaded the first time it is used. Every Python function is reachable with
#' `$`: `spc$read()`, `spc$run()`, `spc$bcr$hotspot_workflow()`, `spc$pl$hotspot_atlas()`, ... with the arguments and
#' documentation of the [Python API](https://github.com/Reynold4k/spaclone/tree/main/docs). reticulate converts the
#' arguments; in addition, a whole number given where a function takes an integer (`rng = 0`, `n_perm = 1000`) arrives
#' as an integer, and a single string given where it takes a list of strings arrives as a one-element list. Results
#' are Python objects; their tables convert to data frames when you access them (`report$tests()`, `hot$regions`).
#'
#' The wrapper functions ([read_spatial()], [run_trust()], [hotspot_workflow()], [lineage_workflow()],
#' [csr_dynamics()], [threadfin_spatial()], [plot_spaclone()]) cover the flagship analyses with R objects in and out.
#'
#' @format A Python module (a thin proxy of `spaclone`, see `system.file("python", package = "spaclone")`), imported
#'   by reticulate on first use.
#' @seealso [install_spaclone()], [spaclone_available()], `reticulate::py_help()` for a function's Python help.
#' @examplesIf spaclone_available()
#' sa <- spc$sim$synthetic_chip(rng = 0)    # a synthetic section with known truth
#' sa
#' head(sa$air)
#' head(names(spc$bcr))
#' @export
spc <- NULL

.state <- new.env(parent = emptyenv())

.onLoad <- function(libname, pkgname) {
  .state$python_path <- normalizePath(system.file("python", package = pkgname, lib.loc = libname), mustWork = FALSE)
  # Registered first and with priority, so that reticulate looks for spaclone when it chooses a Python: it then finds
  # the environment made by install_spaclone() ("r-spaclone") by its own rule for "r-<module>" environments.
  .state$spaclone <- reticulate::import(
    "spaclone",
    delay_load = list(priority = 10L, environment = "r-spaclone")
  )
  spc <<- reticulate::import(
    "spaclone_r",
    delay_load = list(
      before_load = .add_python_path,
      on_load = .remove_python_path,
      on_error = function(e) stop(.no_spaclone_message(conditionMessage(e)), call. = FALSE)
    )
  )
  invisible()
}

# The folder of the proxy module goes on sys.path while it is imported (once; a failed import leaves it there, so that
# a second attempt reports the real cause again).
.add_python_path <- function() {
  sys <- reticulate::import("sys", convert = FALSE)
  if (!.state$python_path %in% reticulate::py_to_r(sys$path)) sys$path$insert(0L, .state$python_path)
  invisible()
}

.remove_python_path <- function() {
  sys <- reticulate::import("sys", convert = FALSE)
  if (.state$python_path %in% reticulate::py_to_r(sys$path)) sys$path$remove(.state$python_path)
  invisible()
}
