#' Can receptor positions be trusted?
#'
#' Runs `spaclone.run()`: receptor QC, filtering and every location-trust test the data allow, judged at the molecule
#' level (do receptor molecules sit on their own cell type or transcript?) and at the clone level (does clone identity
#' follow position?). Only a clone-level signal licenses clone maps and spatial clone statistics.
#'
#' @param data A `SpatialAIR` from [read_spatial()] (or `spc$read()`), or a receptor table.
#' @param ... Arguments of `spaclone.run()`, e.g. `species = "human"`, `min_reads`, `on_tissue`, `cell_type_key`,
#'   `own_types`, `steps`, `n_perm`, `rng` (default seed 0, so results are reproducible).
#' @return A `spaclone_trust` list: `verdict` (overall), `verdict_molecule`, `verdict_clone`, `power`, `status`
#'   (codes of the three verdicts), `tests` (one row per test and locus: observed, chance, ratio, p, BH q, verdict),
#'   `methods` (a methods paragraph with every parameter and reference); the Python report is kept for further calls
#'   ([py_object()], e.g. `py_object(report)$plot()`).
#' @seealso [read_spatial()], [hotspot_workflow()]
#' @examplesIf spaclone_available()
#' sa <- spc$sim$synthetic_chip(rng = 0)
#' report <- run_trust(sa, n_perm = 49)  # fewer permutations than the default 200: a quick example
#' report$verdict
#' report$tests[, c("test", "locus", "observed", "chance", "p_value", "verdict")]
#' @export
run_trust <- function(data, ...) {
  py <- .call_py("run", list(.to_py(data)), .kwargs(list(...)), convert = TRUE)
  .result(
    py, "spaclone_trust",
    verdict = .value(.py_get(py, "verdict")),
    verdict_molecule = .value(.py_get(py, "verdict_molecule")),
    verdict_clone = .value(.py_get(py, "verdict_clone")),
    power = .value(.py_get(py, "power")),
    status = unlist(.value(.py_get(py, "status"))),
    tests = .frame(.py_method(py, "tests")),
    methods = .value(.py_method(py, "methods"))
  )
}

#' Class-switch and hypermutation hotspots, their overlap regions and what the transcriptome says they are
#'
#' Runs `spaclone.bcr.hotspot_workflow()` on one section: heavy-chain records are filtered and merged into loci, the
#' switched share (CSR) and the mutated share (SHM) are mapped with family-wise hotspots against loci shuffled at
#' random, the regions where CSR and SHM hotspots overlap are tested at the clone level, and each region is labelled
#' from the transcriptome around it.
#'
#' @param data A `SpatialAIR` from [read_spatial()] (receptor records with V alignments for SHM, and the GEX).
#' @param ... Arguments of `spaclone.bcr.hotspot_workflow()`, e.g. `species`, `min_reads`, `sigma_um`, `pixel_um`,
#'   `n_perm`, `alpha`, `clone_null`, `markers`, `rng`.
#' @return A `spaclone_hotspots` list: `regions` (one row per CSR and SHM overlap region with its clone-level p-values
#'   `csr_clone_p` / `shm_clone_p` and transcriptome label `gex_label`), `csr_shm_clone` (the confirmatory clone-level
#'   SHM test per CSR hotspot), `summary` (the headline numbers, one row each), `csr_hotspots`, `shm_hotspots`, `qc`
#'   and `messages`; the Python result is kept for further calls and plots ([plot_hotspot_atlas()],
#'   [plot_csr_map()], [lineage_workflow()]).
#' @seealso [plot_hotspot_atlas()], [plot_csr_map()], [lineage_workflow()], [csr_dynamics()]
#' @examplesIf spaclone_available()
#' sa <- spc$sim$synthetic_chip(rng = 0)
#' hot <- hotspot_workflow(sa)
#' hot
#' head(hot$summary)
#' @export
hotspot_workflow <- function(data, ...) {
  py <- .call_py(c("bcr", "hotspot_workflow"), list(.to_py(data)), .kwargs(list(...)), convert = TRUE)
  .result(
    py, "spaclone_hotspots",
    regions = .frame(.py_get(py, "regions")),
    csr_shm_clone = .frame(.table_of(.py_get(py, "csr_shm_clone"))),
    summary = .frame(.py_method(py, "summary")),
    csr_hotspots = .frame(.table_of(.py_get(py, "csr"))),
    shm_hotspots = .frame(.table_of(.py_get(py, "shm"))),
    qc = .frame(.py_get(py, "qc")),
    messages = as.character(unlist(.value(.py_get(py, "messages"))))
  )
}

#' Lineage trees with every tip on the tissue
#'
#' Runs `spaclone.bcr.lineage_workflow()`: germline-rooted trees per exact clone and per group of related clones, each
#' tip with its isotype, mutations and position on the section. It needs each record's contig and V alignment (AIRR
#' `sequence`, `v_sequence_alignment`, `v_germline_alignment`, `v_germline_start`, as IgBLAST and TRUST4 write them).
#'
#' @param data A [hotspot_workflow()] result (tips are then placed in CSR hotspots and tissue compartments), a
#'   `SpatialAIR` or a receptor table.
#' @param ... Arguments of `spaclone.bcr.lineage_workflow()`, e.g. `groupings`, `identity`, `min_tips`, `max_trees`,
#'   `method`, `rng`.
#' @return A `spaclone_lineage` list: `summary` (one row per grouping), `selection` (one row per tree), `drawn` (the
#'   trees selected for figures, in order), `tips` and `clones` (lists of data frames, one per grouping) and `members`
#'   (the exact clones of each related group); the Python result is kept for [plot_lineage_tree()] and
#'   `spc$pl$lineage_gallery()`.
#' @seealso [plot_lineage_tree()], [hotspot_workflow()]
#' @examplesIf spaclone_available()
#' # needs contigs with V alignments, e.g. TRUST4 AIRR tables:
#' # trees <- lineage_workflow(hotspot_workflow(read_spatial("section.h5ad", "airr.tsv")))
#' # trees$drawn
#' @export
lineage_workflow <- function(data, ...) {
  py <- .call_py(c("bcr", "lineage_workflow"), list(.to_py(data)), .kwargs(list(...)), convert = TRUE)
  groupings <- as.character(unlist(.value(.py_get(py, "groupings"))))
  per_grouping <- function(field) {
    tables <- .py_get(py, field)
    stats::setNames(lapply(groupings, function(g) .frame(.glue()$item(tables, g))), groupings)
  }
  .result(
    py, "spaclone_lineage",
    summary = .frame(.py_method(py, "summary")),
    selection = .frame(.py_get(py, "selection")),
    drawn = .frame(.py_method(py, "drawn")),
    tips = per_grouping("tips"),
    clones = per_grouping("clones"),
    members = .frame(.py_get(py, "members"))
  )
}

#' Class-switch dynamics on the tissue (sciCSR)
#'
#' The sciCSR analysis on spatial units in three steps: the CSR potential of every unit (`spaclone.bcr.csr_potential`,
#' isotypes of units without one imputed from their spatial neighbours), a Markov chain that prefers steps towards a
#' higher potential (`spaclone.tl.transition_model`) and, between two sets of states, transition-path-theory fluxes
#' with a randomisation test (`spaclone.tl.tpt_flux`).
#'
#' @param data A [hotspot_workflow()] result (its heavy-chain records; units are loci), a `SpatialAIR` (its receptor
#'   records) or a records / units table.
#' @param states State of each unit for the coarse-grained transitions and the fluxes: a column of the potential table
#'   (e.g. `"isotype"`), a vector with one label per unit (in the order of `potential`) or a named vector (unit id ->
#'   state). `NULL`: no states (potential and chain only).
#' @param source,target State label(s) where reactive paths start and end (e.g. `"IgM"` and `"IgA"`, or two
#'   tissue compartments). Both or neither.
#' @param time_key Column of the potential table that orders the chain (`"csr_pot"`; `"shm"` for an SHM score).
#' @param potential_args,model_args,flux_args Named lists of further arguments of `bcr.csr_potential` (e.g.
#'   `species`, `unit_key`, `mode`), `tl.transition_model` (e.g. `graph`, `k`, `weight`) and `tl.tpt_flux` (e.g.
#'   `n_random`, `null`, `statistic`).
#' @param rng Seed of the chain and of the flux test (unless given in `model_args` / `flux_args`).
#' @return A `spaclone_csr_dynamics` list: `potential` (one row per unit: position, isotype, `csr_pot`, ...),
#'   `transitions` (state-to-state transition probabilities of the chain), `flux` (one row per pair of states: gross
#'   and net flux, null mean, p and BH q), `flux_summary` (total flux, rate and its p-value, ...) and `model` (a
#'   description); the Python objects (`potential`, `model`, `flux`) are kept for [plot_csr_flow()].
#' @references Ng et al. 2023, sciCSR, Nature Methods, doi:10.1038/s41592-023-02060-1.
#' @seealso [plot_csr_flow()], [hotspot_workflow()]
#' @examplesIf spaclone_available()
#' sa <- spc$sim$synthetic_chip(rng = 0)
#' dyn <- csr_dynamics(sa, states = "isotype", source = "IgM", target = "IgA",
#'                     flux_args = list(n_random = 9))   # few draws: a quick example
#' dyn$transitions
#' dyn$flux[, c("from_state", "to_state", "net_flux", "p_value")]
#' @export
csr_dynamics <- function(data, states = NULL, source = NULL, target = NULL, time_key = "csr_pot",
                         potential_args = list(), model_args = list(), flux_args = list(), rng = 0L) {
  if (xor(is.null(source), is.null(target))) stop("give both source and target, or neither", call. = FALSE)
  if (!is.null(source) && is.null(states)) stop("fluxes between source and target need states", call. = FALSE)
  pot <- .call_py(c("bcr", "csr_potential"), list(.records_of(data)), .kwargs(potential_args), convert = FALSE)
  state_key <- NULL
  if (!is.null(states)) {
    if (is.character(states) && length(states) == 1L && is.null(names(states))) {
      state_key <- states
    } else {
      labels <- if (is.null(names(states))) as.list(as.character(states)) else as.list(states)
      pot <- .glue()$with_states(pot, labels)
      state_key <- "state"
    }
  }
  margs <- utils::modifyList(list(time_key = time_key, rng = rng), model_args)
  if (!is.null(state_key)) margs$states <- .null_or(margs$states, state_key)
  model <- .call_py(c("tl", "transition_model"), list(pot), .kwargs(margs), convert = FALSE)
  flux <- NULL
  if (!is.null(source)) {
    fargs <- utils::modifyList(list(source = source, target = target, rng = rng), flux_args)
    flux <- .call_py(c("tl", "tpt_flux"), list(model), .kwargs(fargs), convert = FALSE)
  }
  py <- .glue(TRUE)$namespace(potential = pot, model = model, flux = flux)
  transitions <- if (!is.null(state_key)) .frame(.call_py(c("tl", "coarse_grain"), list(model), convert = FALSE))
  .result(
    py, "spaclone_csr_dynamics",
    potential = .frame(pot),
    transitions = transitions,
    flux = if (!is.null(flux)) .frame(.py_get(flux, "table")),
    flux_summary = if (!is.null(flux)) .value(.py_get(flux, "summary")),
    model = reticulate::py_str(model)
  )
}

#' Threadfin clone states on the tissue
#'
#' Runs `spaclone.ext.threadfin.run()`: Threadfin's clone-state landscape on spatial units (one clone per spot, or per
#' locus), mapped back to the section with calibrated spatial readouts. Needs the Python package threadfin
#' (`install_spaclone(extras = "threadfin")`).
#'
#' @param data A `SpatialAIR` from [read_spatial()] (receptor records and the spot-level GEX with raw counts).
#' @param ... Arguments of `spaclone.ext.threadfin.run()`, e.g. `units` (`"spot"` or `"locus"`), `features`, `context`,
#'   `n_axes`, `rng`.
#' @return A `spaclone_threadfin` list: `summary` (units, clones, axis variance shares, Threadfin's coherence),
#'   `units` (one row per unit: position, clone, axis values, compartment), `clones` (one row per profiled clone),
#'   `axes` and `context_note`; the Python result is kept for [plot_clone_state_map()].
#' @seealso [plot_clone_state_map()]
#' @examplesIf spaclone_available() && reticulate::py_module_available("threadfin")
#' \donttest{
#' tf <- threadfin_spatial(spc$sim$synthetic_chip(rng = 0))
#' tf$summary$n_profiled_clones
#' }
#' @export
threadfin_spatial <- function(data, ...) {
  py <- .call_py(c("ext", "threadfin", "run"), list(.to_py(data)), .kwargs(list(...)), convert = TRUE)
  .result(
    py, "spaclone_threadfin",
    summary = .value(.py_method(py, "summary")),
    units = .frame(.py_get(py, "units")),
    clones = .frame(.py_get(py, "clones")),
    axes = .frame(.py_get(py, "axes")),
    context_note = .value(.py_get(py, "context_note"))
  )
}

#' The Python object behind a spaclone result
#'
#' Every result of [run_trust()], [hotspot_workflow()], [lineage_workflow()], [csr_dynamics()] and
#' [threadfin_spatial()] keeps its Python object, so that any spaclone function can take it. Results can also be passed
#' to Python functions directly (`spc$pl$lineage_gallery(trees, "lineages")`).
#'
#' @param x A spaclone result.
#' @return The Python object (its tables convert to data frames when accessed).
#' @examplesIf spaclone_available()
#' hot <- hotspot_workflow(spc$sim$synthetic_chip(rng = 0))
#' py_object(hot)
#' py_object(hot)$params$sigma_um
#' @export
py_object <- function(x) {
  py <- attr(x, "py", exact = TRUE)
  if (is.null(py)) stop("not a spaclone result (no Python object attached)", call. = FALSE)
  if (reticulate::py_is_null_xptr(py)) {
    stop("the Python object of this result is gone (a new R session?); run the analysis again", call. = FALSE)
  }
  py
}

#' @exportS3Method reticulate::r_to_py
r_to_py.spaclone_result <- function(x, convert = FALSE) py_object(x)

#' @export
print.spaclone_result <- function(x, ...) {
  .print_py(x)
  cat("Elements:", paste(names(x), collapse = ", "), "\n")
  invisible(x)
}

#' @export
print.spaclone_trust <- function(x, ...) {
  cat("spaclone trust report:", x$status[["overall"]], "\n\n")
  cat(strwrap(x$verdict, width = 0.9 * getOption("width")), sep = "\n")
  cols <- intersect(c("test", "level", "locus", "ratio", "p_value", "q_value", "verdict"), names(x$tests))
  if (!is.null(x$tests) && nrow(x$tests)) {
    cat("\n")
    print(utils::head(x$tests[cols], 25L), row.names = FALSE, digits = 3)
  }
  cat("\nElements:", paste(names(x), collapse = ", "), "\n")
  invisible(x)
}

#' @export
print.spaclone_hotspots <- function(x, ...) {
  .print_py(x)
  if (!is.null(x$regions) && nrow(x$regions)) {
    cols <- intersect(c("region_id", "csr_hotspots", "shm_hotspots", "n_loci", "switched_share", "mutated_share",
                        "csr_clone_p", "shm_clone_p", "gex_label"), names(x$regions))
    cat("\n")
    print(x$regions[cols], row.names = FALSE, digits = 3)
  }
  cat("\nElements:", paste(names(x), collapse = ", "), "\n")
  invisible(x)
}

#' @export
print.spaclone_lineage <- function(x, ...) {
  .print_py(x)
  if (!is.null(x$summary)) {
    cat("\n")
    print(x$summary, row.names = FALSE)
  }
  cat("\nElements:", paste(names(x), collapse = ", "), "\n")
  invisible(x)
}

#' @export
print.spaclone_csr_dynamics <- function(x, ...) {
  cat(x$model, "\n")
  cat(nrow(x$potential), "units; mean CSR potential", format(mean(x$potential$csr_pot, na.rm = TRUE), digits = 3),
      "\n")
  if (!is.null(x$flux)) {
    s <- x$flux_summary
    cat("TPT", s$source, "->", s$target, ": rate", format(s$rate, digits = 3), "(p =",
        format(s$rate_p_value, digits = 3), ")\n")
    top <- x$flux[order(-x$flux$net_flux), intersect(c("from_state", "to_state", "net_flux", "p_value", "q_value"),
                                                     names(x$flux))]
    print(utils::head(top, 8L), row.names = FALSE, digits = 3)
  }
  cat("\nElements:", paste(names(x), collapse = ", "), "\n")
  invisible(x)
}

#' @export
print.spaclone_threadfin <- function(x, ...) {
  .print_py(x)
  if (length(x$context_note) && nzchar(x$context_note)) cat("context:", x$context_note, "\n")
  cat("\nElements:", paste(names(x), collapse = ", "), "\n")
  invisible(x)
}

.result <- function(py, class, ...) {
  structure(list(...), class = c(class, "spaclone_result"), py = py)
}

.print_py <- function(x) {
  py <- attr(x, "py", exact = TRUE)
  txt <- if (is.null(py) || reticulate::py_is_null_xptr(py)) {
    "<the Python object of this result is gone; run the analysis again>"
  } else {
    reticulate::py_str(py)
  }
  cat(txt, "\n")
}

.table_of <- function(res) if (.is_none(res)) NULL else .py_get(res, "table")

# The receptor records of a result, a SpatialAIR or a table (as a Python DataFrame).
.records_of <- function(x) {
  if (is.data.frame(x)) {
    return(.df_to_py(x))
  }
  py <- .to_py(x)
  for (field in c("records", "air")) {
    rec <- .py_get(py, field)
    if (!.is_none(rec)) {
      return(rec)
    }
  }
  py
}
