#' Read a spatial transcriptome and its immune-receptor table
#'
#' The R front door of `spaclone.read()`: the expression data and the receptor table of one section become one
#' `SpatialAIR`, the input of every analysis ([run_trust()], [hotspot_workflow()], ...). Files go to the Python reader
#' as they are; R objects are converted directly (counts as a sparse matrix, metadata as `obs`, coordinates as
#' `obsm["spatial"]`) and read with the same rules.
#'
#' @param gex The expression data of one section:
#'   * a file or folder path: `.h5ad`, a Space Ranger Visium or Visium HD bin folder, a Xenium folder, a Stereo-seq
#'     `.gef` / `.gem`, a Slide-seq folder, a SpatialData `.zarr` (everything `spaclone.read` reads);
#'   * a Seurat object (v4 or v5): the `layer` counts of `assay`, the metadata, and the coordinates of its image
#'     (`image`), of a reduction or of two metadata columns (`spatial`);
#'   * a SpatialExperiment (or another SummarizedExperiment): the `assay` counts, `colData()` and `spatialCoords()`
#'     (or the two columns named in `spatial`);
#'   * a Python AnnData (or SpatialData) object.
#' @param receptors The receptor table(s): one or more file paths of any supported format (AIRR TSV from Cell Ranger,
#'   TRUST4, IgBLAST, MiXCR, scirpy or Dandelion; 10x contigs; MiXCR; TRUST4 reports; Change-O; ...), an AIRR
#'   `data.frame` (columns as in the AIRR rearrangement schema; `cell_id` holds the spot / cell id unless `spot_key` is
#'   given), or `NULL` when `gex` holds both (a spaclone store, a scirpy AnnData).
#' @param ... Further arguments of `spaclone.read()`, e.g. `spot_key` (the receptor column holding the spot ids),
#'   `format`, `columns`, `library_id`, `counts`, `unmatched`, `min_overlap`, `bin_size`, `verbose`.
#' @param unit_um Micrometres per coordinate unit: `"auto"` (decided from technology facts only, as in Python: Visium
#'   scale factors with array positions, Stereo-seq coordinate ids, stereopy metadata, Xenium tables; otherwise an
#'   error asks for it), a number, or `c(x, y)`. Coordinates from R objects follow the same rule, so give `unit_um`
#'   when they cannot establish it (e.g. `unit_um = 1` for coordinates in µm).
#' @param assay,layer Seurat assay (default: the default assay) and layer / slot with the raw counts (`"counts"`);
#'   for a SpatialExperiment, `assay` names the assay (default `"counts"`).
#' @param image Seurat image (section) whose coordinates to use, when the object holds several.
#' @param spatial Where the coordinates are, instead of the default (the Seurat image, else a reduction named
#'   `"spatial"`; `spatialCoords()` of a SpatialExperiment): a Seurat reduction name, two metadata / `colData`
#'   column names `c("x", "y")`, or a matrix with two columns (rows named by cell, or in cell order).
#' @param sample_id SpatialExperiment `sample_id` of the section to read, when the object holds several.
#' @return A Python `SpatialAIR`: `$air` (the receptor records as a data frame, with `spot_id`, `x_um`, `y_um`,
#'   `locus`, `clone_id`, ...), `$gex` (the AnnData; coordinates in µm in `obsm["spatial"]`) and `$meta` (every
#'   reading decision with its evidence, `$meta$io`).
#' @seealso [run_trust()], [hotspot_workflow()]; `spc$io$sniff(path)` shows what a file is.
#' @examplesIf spaclone_available()
#' # two files of one section:
#' # sa <- read_spatial("section.h5ad", "airr_rearrangement.tsv")
#' # a Seurat object with an image, and the receptors as an AIRR data frame:
#' # sa <- read_spatial(seurat_obj, read.delim("airr_rearrangement.tsv"))
#'
#' # a self-contained example: the synthetic section of the Python package,
#' # with its receptor records as an AIRR table (the spot id in cell_id)
#' syn <- spc$sim$synthetic_chip(rng = 0)
#' airr <- syn$air
#' airr$cell_id <- airr$spot_id
#' keep <- c("cell_id", "locus", "clone_id", "junction_aa", "junction", "v_call", "d_call",
#'           "j_call", "c_call", "productive", "consensus_count", "umi")
#' sa <- read_spatial(syn$gex, airr[keep], library_id = "synthetic")
#' sa
#' head(sa$air[, c("spot_id", "x_um", "y_um", "locus", "clone_id")])
#' @export
read_spatial <- function(gex, receptors = NULL, ..., unit_um = "auto", assay = NULL, layer = "counts", image = NULL,
                         spatial = NULL, sample_id = NULL) {
  .require_spaclone()
  g <- .gex_arg(gex, assay = assay, layer = layer, image = image, spatial = spatial, sample_id = sample_id)
  r <- .receptor_arg(receptors)
  if (is.numeric(unit_um)) {
    if (length(unit_um) == 2L) {
      unit_um <- reticulate::tuple(as.numeric(unit_um[[1]]), as.numeric(unit_um[[2]]))
    } else if (length(unit_um) != 1L) {
      stop("unit_um must be \"auto\", a number or c(x, y)", call. = FALSE)
    }
  }
  kw <- .kwargs(c(list(unit_um = unit_um), list(...)))
  .call_py("read", if (is.null(r)) list(g) else list(g, r), kw, convert = TRUE)
}

.gex_arg <- function(gex, assay, layer, image, spatial, sample_id) {
  if (is.character(gex)) {
    if (length(gex) != 1L) stop("gex must be one file or folder", call. = FALSE)
    return(path.expand(gex))
  }
  if (.is_py(gex)) {
    return(gex)
  }
  parts <- if (inherits(gex, "Seurat")) {
    .seurat_parts(gex, assay = assay, layer = layer, image = image, spatial = spatial)
  } else if (methods::is(gex, "SummarizedExperiment")) {
    .se_parts(gex, assay = assay, spatial = spatial, sample_id = sample_id)
  } else {
    stop("gex must be a file path, a Seurat object, a SpatialExperiment or a Python AnnData (got ",
      class(gex)[1], ")",
      call. = FALSE
    )
  }
  .anndata(parts$counts, obs = parts$obs, xy = parts$xy, uns = parts$uns)
}

.receptor_arg <- function(receptors) {
  if (is.null(receptors) || .is_py(receptors)) {
    return(receptors)
  }
  if (is.character(receptors)) {
    paths <- path.expand(receptors)
    return(if (length(paths) == 1L) paths else as.list(paths))
  }
  if (is.data.frame(receptors)) {
    return(.airr_to_py(receptors))
  }
  stop("receptors must be file path(s), a data frame (AIRR columns) or a Python object", call. = FALSE)
}
