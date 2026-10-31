# Moving data between R and Python. Nothing here computes: values are carried over unchanged, with R's missing
# values kept missing (reticulate turns NA in integer / logical columns into -2147483648 / FALSE, so those columns go
# over as doubles and are restored on the Python side; see inst/python/spaclone_r/glue.py).

.null_or <- function(x, y) if (is.null(x)) y else x

.is_py <- function(x) inherits(x, "python.builtin.object")

.is_none <- function(x) is.null(x) || inherits(x, "python.builtin.NoneType")

# ------------------------------------------------------------------------------------------------- R -> Python

# Any argument for a Python call: results give their Python object, data frames go over with missing values intact,
# named vectors become dicts; everything else is left to reticulate.
.to_py <- function(x) {
  if (inherits(x, "spaclone_result")) {
    return(py_object(x))
  }
  if (.is_py(x)) {
    return(x)
  }
  if (is.data.frame(x)) {
    return(.df_to_py(x))
  }
  if (is.atomic(x) && !is.null(names(x)) && length(x) && !is.factor(x)) {
    return(as.list(x))
  }
  x
}

# Named arguments for a Python call, as a dict (an empty one when there are none); NULL becomes None.
.kwargs <- function(args) {
  if (!length(args)) {
    return(reticulate::dict())
  }
  nm <- names(args)
  if (is.null(nm) || any(!nzchar(nm))) {
    stop("additional arguments must be named: they are passed by name to the Python function", call. = FALSE)
  }
  reticulate::py_dict(nm, unname(lapply(args, .to_py)), convert = FALSE)
}

.has_rownames <- function(df) .row_names_info(df, type = 1L) > 0L

# A data frame as a pandas DataFrame (row names, or `index`, become the index).
.df_to_py <- function(df, index = NULL) {
  df <- as.data.frame(df, stringsAsFactors = FALSE, optional = TRUE)
  if (is.null(index) && .has_rownames(df)) index <- rownames(df)
  logical <- character()
  for (j in seq_along(df)) {
    v <- df[[j]]
    if (is.logical(v) && anyNA(v)) {
      df[[j]] <- as.numeric(v)
      logical <- c(logical, names(df)[j])
    } else if (is.integer(v) && !is.factor(v) && anyNA(v)) {
      df[[j]] <- as.numeric(v)
    } else if (is.list(v)) {
      df[[j]] <- vapply(v, function(e) if (is.null(e)) NA_character_ else paste(as.character(e), collapse = ";"), "")
    } else if (inherits(v, c("Date", "POSIXt"))) {
      df[[j]] <- ifelse(is.na(v), NA_character_, as.character(v))
    }
  }
  rownames(df) <- NULL
  .glue()$frame_from_r(
    reticulate::r_to_py(df),
    index = if (is.null(index)) NULL else as.character(index),
    logical = if (length(logical)) as.list(logical) else NULL
  )
}

.AIRR_COUNTS <- c("consensus_count", "duplicate_count", "umi_count")

# A receptor (AIRR) table as the Python reader sees a file: every column text, except the AIRR counts (numbers).
.airr_to_py <- function(df) {
  df <- as.data.frame(df, stringsAsFactors = FALSE, optional = TRUE)
  for (j in seq_along(df)) {
    v <- df[[j]]
    if (names(df)[j] %in% .AIRR_COUNTS) {
      df[[j]] <- suppressWarnings(as.numeric(as.character(v)))
    } else if (is.logical(v)) {
      df[[j]] <- ifelse(is.na(v), NA_character_, ifelse(v, "T", "F"))
    } else if (is.factor(v)) {
      df[[j]] <- as.character(v)
    } else if (is.numeric(v)) {
      out <- if (is.integer(v)) {
        as.character(v)
      } else {
        format(v, scientific = FALSE, trim = TRUE, digits = 15, drop0trailing = TRUE)
      }
      out[is.na(v)] <- NA_character_
      df[[j]] <- out
    } else if (is.list(v)) {
      df[[j]] <- vapply(v, function(e) if (is.null(e)) NA_character_ else paste(as.character(e), collapse = ";"), "")
    }
  }
  rownames(df) <- NULL
  .glue()$frame_from_r(reticulate::r_to_py(df))
}

# A sparse dgCMatrix from any matrix-like expression object (base, Matrix, DelayedArray, ...).
.as_dgc <- function(m) {
  if (inherits(m, "dgCMatrix")) {
    return(m)
  }
  if (is.data.frame(m)) m <- as.matrix(m)
  if (is.matrix(m)) storage.mode(m) <- "double"
  out <- tryCatch(
    methods::as(methods::as(methods::as(m, "dMatrix"), "generalMatrix"), "CsparseMatrix"),
    error = function(e) tryCatch(methods::as(m, "dgCMatrix"), error = function(e) NULL)
  )
  if (!inherits(out, "dgCMatrix")) {
    stop("cannot convert the expression matrix (class ", class(m)[1], ") to a sparse dgCMatrix", call. = FALSE)
  }
  out
}

# Coordinates given as a matrix / data frame: two numeric columns, rows named by cell or in cell order.
.xy_matrix <- function(xy, cells) {
  xy <- as.matrix(xy)
  if (!is.numeric(xy) || ncol(xy) < 2L) stop("spatial coordinates must have two numeric columns (x, y)", call. = FALSE)
  if (!is.null(rownames(xy))) {
    i <- match(cells, rownames(xy))
    if (anyNA(i)) {
      stop(sum(is.na(i)), " cells have no coordinates, e.g. ", paste(utils::head(cells[is.na(i)], 3), collapse = ", "),
        call. = FALSE
      )
    }
    xy <- xy[i, , drop = FALSE]
  } else if (nrow(xy) != length(cells)) {
    stop("spatial coordinates have ", nrow(xy), " rows for ", length(cells), " cells", call. = FALSE)
  }
  unname(xy[, 1:2, drop = FALSE])
}

# The AnnData spaclone.read takes: raw counts (cells x genes), obs metadata, coordinates in source units, uns.
.anndata <- function(counts, obs = NULL, xy = NULL, uns = NULL) {
  m <- .as_dgc(counts)
  cells <- colnames(m)
  genes <- rownames(m)
  if (is.null(cells) || anyDuplicated(cells)) {
    stop("the expression matrix needs unique cell / spot names (its column names)", call. = FALSE)
  }
  if (is.null(genes) || anyDuplicated(genes)) {
    stop("the expression matrix needs unique gene names (its row names)", call. = FALSE)
  }
  if (!is.null(xy)) {
    xy <- .xy_matrix(xy, cells)
    if (anyNA(xy) || any(!is.finite(xy))) stop("spatial coordinates contain missing or infinite values", call. = FALSE)
    storage.mode(xy) <- "double"
  }
  obs_py <- if (!is.null(obs) && ncol(obs)) .df_to_py(obs, index = cells) else NULL
  .glue()$anndata_from_r(
    .np(m@x), .np(m@i), .np(m@p), ncol(m), nrow(m), cells, genes,
    obs = obs_py, xy = xy, uns = uns
  )
}

# An R vector as a 1-D NumPy array (not a Python list).
.np <- function(v) {
  dim(v) <- length(v)
  reticulate::r_to_py(v)
}

# ---------------------------------------------------------------------------------------------- Seurat objects

.so <- function(name) getExportedValue("SeuratObject", name)

.seurat_counts <- function(x, assay, layer) {
  if (exists("LayerData", envir = asNamespace("SeuratObject"), inherits = FALSE)) {
    a <- x[[assay]]
    layers <- .so("Layers")(a, search = layer)
    if (!length(layers)) {
      stop("assay '", assay, "' has no layer '", layer, "' (layers: ", paste(.so("Layers")(a), collapse = ", "), ")",
        call. = FALSE
      )
    }
    if (length(layers) > 1L) a <- .so("JoinLayers")(a, layers = layer)
    return(.so("LayerData")(a, layer = layer))
  }
  .so("GetAssayData")(x, assay = assay, slot = layer)
}

# Coordinates of one Seurat image, with the Visium array positions, tissue flags and scale factors when it has them.
.image_coords <- function(img) {
  if (methods::.hasSlot(img, "coordinates")) {
    cc <- as.data.frame(methods::slot(img, "coordinates"))
  } else {
    gtc <- .so("GetTissueCoordinates")
    cc <- as.data.frame(tryCatch(gtc(img, scale = NULL), error = function(e) gtc(img)))
  }
  ids <- if ("cell" %in% names(cc)) as.character(cc$cell) else rownames(cc)
  if (all(c("imagecol", "imagerow") %in% names(cc))) {
    xy <- cbind(cc$imagecol, cc$imagerow)
  } else if (all(c("x", "y") %in% names(cc))) {
    xy <- cbind(cc$x, cc$y)
  } else {
    stop("no x / y coordinates in the image (columns: ", paste(names(cc), collapse = ", "), ")", call. = FALSE)
  }
  storage.mode(xy) <- "double"
  rownames(xy) <- ids
  out <- list(xy = xy)
  if (all(c("row", "col") %in% names(cc))) {
    out$array <- data.frame(array_row = cc$row, array_col = cc$col, row.names = ids)
  }
  if ("tissue" %in% names(cc)) out$tissue <- stats::setNames(as.integer(cc$tissue) == 1L, ids)
  if (methods::.hasSlot(img, "scale.factors")) {
    sf <- methods::slot(img, "scale.factors")
    vals <- list(
      spot_diameter_fullres = sf$spot, fiducial_diameter_fullres = sf$fiducial,
      tissue_hires_scalef = sf$hires, tissue_lowres_scalef = sf$lowres
    )
    vals <- vals[vapply(vals, function(v) is.numeric(v) && length(v) == 1L && is.finite(v), logical(1))]
    if (length(vals)) out$scalefactors <- lapply(vals, as.numeric)
  }
  out
}

.seurat_parts <- function(x, assay = NULL, layer = "counts", image = NULL, spatial = NULL) {
  if (!requireNamespace("SeuratObject", quietly = TRUE)) {
    stop("reading a Seurat object needs the R package SeuratObject", call. = FALSE)
  }
  assay <- .null_or(assay, .so("DefaultAssay")(x))
  m <- .seurat_counts(x, assay, layer)
  order <- intersect(colnames(x), colnames(m)) # joined v5 layers can come back grouped: keep the object's order
  if (!identical(order, colnames(m))) m <- m[, order, drop = FALSE]
  cells <- colnames(m)
  meta <- x[[]]
  images <- .so("Images")(x)
  if (!is.null(image) && !image %in% images) {
    stop("no image '", image, "' in the Seurat object (images: ", paste(images, collapse = ", "), ")", call. = FALSE)
  }
  xy <- NULL
  uns <- NULL
  if (is.null(spatial) && length(images)) {
    if (is.null(image)) {
      if (length(images) > 1L) {
        stop("the Seurat object holds several images (", paste(images, collapse = ", "), "); spaclone reads one ",
          "section at a time: pass image = one of them",
          call. = FALSE
        )
      }
      image <- images
    }
    img <- x[[image]]
    co <- .image_coords(img)
    keep <- cells[cells %in% rownames(co$xy)]
    if (!length(keep)) stop("no cell of assay '", assay, "' has coordinates in image '", image, "'", call. = FALSE)
    if (length(keep) < length(cells)) {
      m <- m[, keep, drop = FALSE]
      cells <- keep
    }
    xy <- co$xy[cells, , drop = FALSE]
    meta <- meta[cells, , drop = FALSE]
    if (!is.null(co$array) && !all(c("array_row", "array_col") %in% names(meta))) {
      meta$array_row <- co$array[cells, "array_row"]
      meta$array_col <- co$array[cells, "array_col"]
    }
    if (!is.null(co$tissue) && !"in_tissue" %in% names(meta)) meta$in_tissue <- unname(co$tissue[cells])
    if (!is.null(co$scalefactors)) uns <- list(spatial = stats::setNames(list(list(scalefactors = co$scalefactors)), image))
  } else if (is.character(spatial) && length(spatial) == 1L) {
    reductions <- .so("Reductions")(x)
    if (!spatial %in% reductions) {
      stop("spatial = '", spatial, "' is not a reduction of the Seurat object (reductions: ",
        paste(reductions, collapse = ", "), "); give a reduction or two metadata columns",
        call. = FALSE
      )
    }
    xy <- .so("Embeddings")(x, reduction = spatial)
  } else if (is.character(spatial) && length(spatial) == 2L) {
    if (!all(spatial %in% names(meta))) {
      stop("metadata has no column(s) ", paste(setdiff(spatial, names(meta)), collapse = ", "), call. = FALSE)
    }
    xy <- as.matrix(meta[, spatial])
    rownames(xy) <- rownames(meta)
  } else if (!is.null(spatial)) {
    xy <- spatial
  } else if ("spatial" %in% .so("Reductions")(x)) {
    xy <- .so("Embeddings")(x, reduction = "spatial")
  }
  list(counts = m, obs = meta[cells, , drop = FALSE], xy = xy, uns = uns)
}

# ------------------------------------------------------------------------- SpatialExperiment / SummarizedExperiment

.se_parts <- function(x, assay = NULL, spatial = NULL, sample_id = NULL) {
  if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
    stop("reading a SpatialExperiment needs the R package SummarizedExperiment", call. = FALSE)
  }
  if (is.null(assay)) {
    assay <- if ("counts" %in% SummarizedExperiment::assayNames(x)) "counts" else 1L
  }
  m <- SummarizedExperiment::assay(x, assay, withDimnames = TRUE)
  cells <- colnames(x)
  if (is.null(cells) || anyDuplicated(cells)) {
    stop("the SpatialExperiment needs unique column names (spot / cell barcodes)", call. = FALSE)
  }
  obs <- as.data.frame(SummarizedExperiment::colData(x), optional = TRUE)
  obs <- obs[vapply(obs, function(v) is.atomic(v) && is.null(dim(v)), logical(1))]
  rownames(obs) <- cells
  keep <- rep(TRUE, length(cells))
  if ("sample_id" %in% names(obs)) {
    ids <- unique(as.character(obs$sample_id))
    if (!is.null(sample_id)) {
      keep <- as.character(obs$sample_id) %in% sample_id
      if (!any(keep)) stop("no column has sample_id ", sample_id, " (samples: ", paste(ids, collapse = ", "), ")", call. = FALSE)
    } else if (length(ids) > 1L) {
      stop("the object holds several samples (", paste(ids, collapse = ", "), "); spaclone reads one section at a ",
        "time: pass sample_id = one of them",
        call. = FALSE
      )
    }
  }
  spe <- methods::is(x, "SpatialExperiment")
  coords <- if (spe) getExportedValue("SpatialExperiment", "spatialCoords")(x) else NULL
  xy <- NULL
  if (is.null(spatial)) {
    if (!is.null(coords) && ncol(coords) >= 2L) xy <- coords
  } else if (is.character(spatial) && length(spatial) == 2L) {
    if (!is.null(coords) && all(spatial %in% colnames(coords))) {
      xy <- coords[, spatial, drop = FALSE]
    } else if (all(spatial %in% names(obs))) {
      xy <- as.matrix(obs[, spatial])
    } else {
      stop("spatial = c(\"", paste(spatial, collapse = "\", \""), "\") names neither spatialCoords nor colData ",
        "columns",
        call. = FALSE
      )
    }
  } else if (is.character(spatial)) {
    stop("spatial must name two columns (x, y) of spatialCoords() or colData()", call. = FALSE)
  } else {
    xy <- spatial
  }
  if (!is.null(xy)) {
    xy <- as.matrix(xy)
    if (is.null(rownames(xy)) && nrow(xy) == length(cells)) rownames(xy) <- cells
  }
  if (!all(keep)) {
    m <- m[, keep, drop = FALSE]
    obs <- obs[keep, , drop = FALSE]
    cells <- cells[keep]
  }
  list(counts = m, obs = obs, xy = if (is.null(xy)) NULL else xy[cells, , drop = FALSE], uns = NULL)
}

# ------------------------------------------------------------------------------------------------- Python -> R

# A pandas table as a data frame (index kept as the first column when it holds labels; see glue.frame_for_r).
.frame <- function(x, index = NULL) {
  if (.is_none(x)) {
    return(NULL)
  }
  res <- .glue(TRUE)$frame_for_r(x, index)
  df <- res[[1]]
  if (is.null(df)) {
    return(NULL)
  }
  if (!is.data.frame(df)) stop("could not convert a pandas table to a data frame", call. = FALSE)
  attr(df, "pandas.index") <- NULL
  logical <- unlist(res[[2]])
  for (col in logical) df[[col]] <- as.logical(df[[col]])
  for (j in seq_along(df)) if (is.double(df[[j]])) df[[j]][is.nan(df[[j]])] <- NA_real_
  rownames(df) <- NULL
  df
}

# A Python value (str, number, dict, list) as R; NULL for None.
.value <- function(x) {
  if (.is_none(x)) {
    return(NULL)
  }
  reticulate::py_to_r(x)
}

# Attribute / method of a Python object, unconverted.
.py_get <- function(obj, name) .glue()$attr(obj, name)

.py_method <- function(obj, name, ...) {
  args <- list(...)
  .glue()$method(obj, name, unname(lapply(args, .to_py)))
}
