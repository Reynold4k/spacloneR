png_magic <- function(path) identical(readBin(path, "raw", 8L), as.raw(c(0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a)))

test_that("plot_spaclone writes, returns and draws any spaclone figure", {
  skip_if_no_spaclone()
  sa <- fixture("chip")
  f <- tempfile(fileext = ".png")
  out <- plot_spaclone("spatial_records", sa, color = "truth", size = 2, file = f, output = "file")
  expect_identical(out, f)
  expect_true(png_magic(f))
  ras <- plot_spaclone("spatial_records", sa, output = "raster")
  expect_true(inherits(ras, c("nativeRaster", "raster")))
  expect_gt(length(dim(ras)), 1L)
  dev <- tempfile(fileext = ".png")
  grDevices::png(dev, width = 400, height = 300)
  shown <- plot_spaclone("trust_report", fixture("trust"))
  grDevices::dev.off()
  expect_true(file.exists(shown))
  expect_true(png_magic(dev))
  expect_error(plot_spaclone("no_such_plot", sa), "no function")
  expect_error(plot_spaclone(42), "name of a spaclone.pl function")
})

test_that("the flagship shortcuts draw their figures", {
  skip_if_no_spaclone()
  hot <- fixture("hot")
  expect_true(png_magic(plot_hotspot_atlas(hot, dpi = 40, output = "file")))
  expect_true(png_magic(plot_csr_map(hot, dpi = 40, output = "file")))
  expect_true(png_magic(plot_clone_map(fixture("chip"), n_top = 2, output = "file")))
  dyn <- csr_dynamics(hot, states = "isotype")
  expect_true(png_magic(plot_csr_flow(dyn, output = "file")))
  if (reticulate::py_module_available("threadfin")) {
    expect_true(png_magic(plot_clone_state_map(fixture("threadfin"), output = "file")))
  }
})
