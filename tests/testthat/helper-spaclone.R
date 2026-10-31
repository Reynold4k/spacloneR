# Tests that need the Python package skip cleanly without it.
skip_if_no_spaclone <- function() {
  testthat::skip_if_not(spaclone_available(), "Python package spaclone not available")
}

skip_if_no_py_module <- function(module) {
  skip_if_no_spaclone()
  testthat::skip_if_not(reticulate::py_module_available(module), paste("Python module", module, "not available"))
}

# The synthetic section of the Python package and results on it, computed once per test run.
.fixtures <- new.env(parent = emptyenv())

fixture <- function(name) {
  if (!exists(name, envir = .fixtures, inherits = FALSE)) {
    value <- suppressWarnings(switch(name,
      chip = spc$sim$synthetic_chip(rng = 0L),
      trust = run_trust(fixture("chip")),
      hot = hotspot_workflow(fixture("chip")),
      parts = synthetic_parts(),
      threadfin = threadfin_spatial(fixture("chip")),
      stop("unknown fixture ", name)
    ))
    assign(name, value, envir = .fixtures)
  }
  get(name, envir = .fixtures, inherits = FALSE)
}

# The synthetic GEX as R objects: counts (genes x spots dgCMatrix), obs data frame, coordinates (um), receptor table.
synthetic_parts <- function() {
  sa <- fixture("chip")
  g <- sa$gex
  glue <- spaclone:::.glue()
  mx <- reticulate::py_to_r(glue$matrix_for_r(glue$attr(g, "X")))
  genes <- as.character(reticulate::py_to_r(glue$method(glue$attr(g, "var_names"), "tolist")))
  cells <- as.character(reticulate::py_to_r(glue$method(glue$attr(g, "obs_names"), "tolist")))
  counts <- methods::new("dgCMatrix",
    x = as.numeric(mx$x), i = as.integer(mx$i), p = as.integer(mx$p),
    Dim = c(as.integer(mx$n_vars), as.integer(mx$n_obs)), Dimnames = list(genes, cells)
  )
  xy <- reticulate::py_to_r(glue$item(glue$attr(g, "obsm"), "spatial"))
  rownames(xy) <- cells
  # the records as an AIRR table: the spot id in cell_id, AIRR columns only
  air <- sa$air
  air$cell_id <- air$spot_id
  keep <- c("cell_id", "locus", "clone_id", "junction_aa", "junction", "v_call", "d_call", "j_call", "c_call",
            "productive", "consensus_count", "umi")
  list(counts = counts, obs = g$obs, xy = xy, cells = cells, air = air[keep], gex = g)
}

# The trust report of the reference read (AnnData + data frame), computed once.
fixture_trust_reference <- function() {
  if (!exists("trust_reference", envir = .fixtures, inherits = FALSE)) {
    parts <- fixture("parts")
    sa <- suppressWarnings(read_spatial(parts$gex, parts$air, library_id = "synthetic"))
    assign("trust_reference", run_trust(sa), envir = .fixtures)
  }
  get("trust_reference", envir = .fixtures, inherits = FALSE)
}

# spaclone's warnings arrive as R warnings; tests that are not about them silence them.
quiet <- function(expr) suppressWarnings(expr)
