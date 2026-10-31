# The same section read from a Python AnnData, a Seurat object and a SpatialExperiment gives the same records and the
# same trust report.

read_reference <- function() {
  parts <- fixture("parts")
  quiet(read_spatial(parts$gex, parts$air, library_id = "synthetic"))
}

same_records <- function(a, b) {
  x <- a$air
  y <- b$air
  expect_identical(nrow(x), nrow(y))
  expect_identical(x$spot_id, y$spot_id)
  expect_identical(x$clone_id, y$clone_id)
  expect_equal(x$x_um, y$x_um)
  expect_equal(x$y_um, y$y_um)
}

test_that("an AIRR data frame reads like the same table written to a file", {
  skip_if_no_spaclone()
  parts <- fixture("parts")
  sa <- read_reference()
  expect_s3_class(sa$air, "data.frame")
  expect_true(all(c("spot_id", "x_um", "y_um", "locus", "clone_id") %in% names(sa$air)))
  expect_match(sa$meta$unit_rule, "already in")
  tsv <- tempfile(fileext = ".tsv")
  utils::write.table(parts$air, tsv, sep = "\t", quote = FALSE, na = "", row.names = FALSE)
  from_file <- quiet(read_spatial(parts$gex, tsv, library_id = "synthetic"))
  same_records(sa, from_file)
  expect_identical(sa$air$productive, from_file$air$productive)
  expect_identical(sa$air$consensus_count, from_file$air$consensus_count)
  expect_identical(sa$air$c_call, from_file$air$c_call)
})

test_that("a Seurat object (image, reduction or metadata columns) reads like the AnnData", {
  skip_if_no_spaclone()
  skip_if_not_installed("SeuratObject")
  parts <- fixture("parts")
  so <- SeuratObject::CreateSeuratObject(parts$counts, meta.data = parts$obs)
  so[["fov"]] <- SeuratObject::CreateFOV(
    data.frame(x = parts$xy[, 1], y = parts$xy[, 2], cell = parts$cells),
    type = "centroids", assay = "RNA", key = "fov_"
  )
  ref <- read_reference()
  sa <- quiet(read_spatial(so, parts$air, library_id = "synthetic", unit_um = 1))
  same_records(sa, ref)
  expect_identical(sa$meta$n_genes, ref$meta$n_genes)
  expect_identical(run_trust(sa)$tests[c("observed", "chance", "p_value")],
                   fixture_trust_reference()$tests[c("observed", "chance", "p_value")])

  so2 <- SeuratObject::CreateSeuratObject(parts$counts, meta.data = cbind(parts$obs, sx = parts$xy[, 1], sy = parts$xy[, 2]))
  same_records(quiet(read_spatial(so2, parts$air, library_id = "synthetic", unit_um = 1,
                                  spatial = c("sx", "sy"))), ref)
  emb <- parts$xy
  colnames(emb) <- c("spatial_1", "spatial_2")
  so2[["spatial"]] <- SeuratObject::CreateDimReducObject(embeddings = emb, key = "spatial_", assay = "RNA")
  same_records(quiet(read_spatial(so2, parts$air, library_id = "synthetic", unit_um = 1)), ref)
})

test_that("Seurat v5 split layers are joined before reading", {
  skip_if_no_spaclone()
  skip_if_not_installed("SeuratObject", "5.0.0")
  parts <- fixture("parts")
  so <- SeuratObject::CreateSeuratObject(parts$counts, meta.data = parts$obs)
  so[["RNA"]] <- split(so[["RNA"]], f = so$compartment)
  expect_gt(length(SeuratObject::Layers(so[["RNA"]], search = "counts")), 1L)
  so[["fov"]] <- SeuratObject::CreateFOV(
    data.frame(x = parts$xy[, 1], y = parts$xy[, 2], cell = parts$cells),
    type = "centroids", assay = "RNA", key = "fov_"
  )
  same_records(quiet(read_spatial(so, parts$air, library_id = "synthetic", unit_um = 1)), read_reference())
  m <- spaclone:::.seurat_counts(so, "RNA", "counts")
  expect_equal(m[, parts$cells], parts$counts)
})

test_that("Seurat coordinates without a known unit ask for unit_um", {
  skip_if_no_spaclone()
  skip_if_not_installed("SeuratObject")
  parts <- fixture("parts")
  so <- SeuratObject::CreateSeuratObject(parts$counts, meta.data = cbind(parts$obs, sx = parts$xy[, 1], sy = parts$xy[, 2]))
  expect_error(quiet(read_spatial(so, parts$air, spatial = c("sx", "sy"))), "unit_um")
})

test_that("a Visium image gives its unit from the scale factors and the spot array", {
  skip_if_no_spaclone()
  skip_if_not_installed("Seurat")
  skip_if_not_installed("SeuratObject")
  # a 12 x 12 hexagonal Visium-like array: spots two array columns apart are 100 um = 80 px apart (1.25 um per px)
  grid <- expand.grid(col = 0:23, row = 0:11)
  grid <- grid[(grid$col + grid$row) %% 2 == 0, ]
  barcodes <- sprintf("SPOT%03d-1", seq_len(nrow(grid)))
  coords <- data.frame(tissue = 1L, row = grid$row, col = grid$col, imagerow = 1000 + grid$row * 69.28,
                       imagecol = 1000 + grid$col * 40, row.names = barcodes)
  counts <- Matrix::rsparsematrix(30, nrow(grid), 0.2, rand.x = function(n) stats::rpois(n, 5) + 1)
  dimnames(counts) <- list(paste0("Gene", 1:30), barcodes)
  so <- SeuratObject::CreateSeuratObject(methods::as(counts, "CsparseMatrix"), assay = "Spatial")
  img <- methods::new("VisiumV1",
    image = array(0, c(4, 4, 3)), scale.factors = Seurat::scalefactors(spot = 52, fiducial = 80, hires = 0.2, lowres = 0.06),
    coordinates = coords, spot.radius = 0.01, assay = "Spatial", key = "slice1_"
  )
  so[["slice1"]] <- img
  airr <- data.frame(
    cell_id = barcodes[1:20], sequence_id = paste0("r", 1:20), locus = "IGH", v_call = "IGHV1-1*01",
    j_call = "IGHJ1*01", c_call = "IGHM", junction_aa = "CARDYW", productive = "T", consensus_count = 5
  )
  sa <- read_spatial(so, airr)
  expect_equal(sa$meta$um_per_unit, 1.25, tolerance = 1e-6)
  expect_match(sa$meta$unit_rule, "Visium")
  expect_identical(nrow(sa$air), 20L)
})

test_that("a SpatialExperiment reads like the AnnData", {
  skip_if_no_spaclone()
  skip_if_not_installed("SpatialExperiment")
  parts <- fixture("parts")
  spe <- SpatialExperiment::SpatialExperiment(
    assays = list(counts = parts$counts), colData = S4Vectors::DataFrame(parts$obs, check.names = FALSE),
    spatialCoords = unname(parts$xy)
  )
  colnames(spe) <- parts$cells
  sa <- quiet(read_spatial(spe, parts$air, library_id = "synthetic", unit_um = 1))
  same_records(sa, read_reference())
  expect_identical(run_trust(sa)$tests[c("observed", "chance", "p_value")],
                   fixture_trust_reference()$tests[c("observed", "chance", "p_value")])
})

test_that("unclear input stops with a clear message", {
  skip_if_no_spaclone()
  expect_error(read_spatial(list(1)), "file path, a Seurat object")
  expect_error(read_spatial("x.h5ad", receptors = 1), "receptors must be")
  expect_error(read_spatial(fixture("parts")$gex, fixture("parts")$air, unit_um = 1:3), "unit_um")
  # spaclone's warnings are R warnings
  expect_warning(read_spatial(fixture("parts")$gex, fixture("parts")$air, library_id = "synthetic"),
                 "PairedReadWarning: read: 225 receptor records")
})
