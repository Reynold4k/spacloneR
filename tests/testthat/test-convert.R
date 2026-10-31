test_that("data frames cross to pandas and back with missing values intact", {
  skip_if_no_spaclone()
  df <- data.frame(
    s = c("x", NA, "z"), i = c(1L, NA, 3L), b = c(TRUE, NA, FALSE), d = c(1.5, NA, 2),
    f = factor(c("u", NA, "v")), j = 1:3, row.names = c("r1", "r2", "r3"), stringsAsFactors = FALSE
  )
  p <- spaclone:::.df_to_py(df)
  dtypes <- reticulate::py_str(p$dtypes)
  expect_match(dtypes, "boolean")
  back <- spaclone:::.frame(p)
  expect_identical(back$index, c("r1", "r2", "r3"))
  expect_identical(back$s, df$s)
  expect_equal(back$i, c(1, NA, 3))
  expect_identical(back$b, df$b)
  expect_equal(back$d, df$d)
  expect_identical(as.character(back$f), as.character(df$f))
  expect_equal(back$j, 1:3)
})

test_that("AIRR data frames are typed like a file: text, with numeric counts", {
  skip_if_no_spaclone()
  df <- data.frame(
    cell_id = c("1-2", "3-4"), productive = c(TRUE, NA), v_germline_start = c(1L, NA),
    v_identity = c(0.95, 1), consensus_count = c("5", "7"), stringsAsFactors = FALSE
  )
  p <- spaclone:::.airr_to_py(df)
  back <- spaclone:::.frame(p)
  expect_identical(back$productive, c("T", NA))
  expect_identical(back$v_germline_start, c("1", NA))
  expect_identical(back$v_identity, c("0.95", "1"))
  expect_equal(back$consensus_count, c(5, 7))
})

test_that("matrices of any kind become dgCMatrix", {
  m <- matrix(c(0, 1, 2, 0), 2, dimnames = list(c("g1", "g2"), c("c1", "c2")))
  s <- spaclone:::.as_dgc(m)
  expect_s4_class(s, "dgCMatrix")
  expect_equal(as.matrix(s), m)
  expect_s4_class(spaclone:::.as_dgc(methods::as(s, "TsparseMatrix")), "dgCMatrix")
})

test_that("an AnnData built from R parts holds the same counts, obs and coordinates", {
  skip_if_no_spaclone()
  parts <- fixture("parts")
  a <- spaclone:::.anndata(parts$counts, obs = parts$obs, xy = parts$xy)
  expect_equal(unlist(reticulate::py_to_r(spaclone:::.glue()$attr(a, "shape"))), rev(dim(parts$counts)))
  glue <- spaclone:::.glue()
  same <- reticulate::py_eval("lambda a, b: bool((a.X != b.X).nnz == 0 and (a.obsm['spatial'] == b.obsm['spatial']).all() and str(a.X.dtype) == str(b.X.dtype) and list(a.obs_names) == list(b.obs_names) and list(a.var_names) == list(b.var_names))")
  expect_true(same(a, parts$gex))
})
