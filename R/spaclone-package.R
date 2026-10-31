#' spaclone: spatial BCR and TCR analysis from R
#'
#' An R interface to the Python package [spaclone](https://github.com/Reynold4k/spaclone): spatial immune-receptor
#' tables analysed together with the spatial transcriptome, with every position checked against random placement.
#' The analyses run in spaclone itself through reticulate, so their results are those of the Python package.
#'
#' * Set up once: [install_spaclone()]; check with [spaclone_available()].
#' * Read: [read_spatial()] (files, Seurat, SpatialExperiment, AIRR data frames).
#' * Trust first: [run_trust()].
#' * Biology: [hotspot_workflow()], [lineage_workflow()], [csr_dynamics()], [threadfin_spatial()].
#' * Figures: [plot_spaclone()] and the [flagship plots][flagship_plots].
#' * Everything else: [spc], the Python package itself.
#'
#' @keywords internal
#' @importFrom Matrix sparseMatrix
"_PACKAGE"
