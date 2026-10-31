test_that("pip requirements are built from extras and versions", {
  spec <- spaclone:::.pip_spec
  expect_equal(spec(), "spaclone>=1.0.1")
  expect_equal(spec(c("full", "threadfin")), "spaclone[full,threadfin]>=1.0.1")
  expect_equal(spec("scicsr", "1.0.1"), "spaclone[scicsr]==1.0.1")
  expect_equal(spec(NULL, NULL), "spaclone")
  expect_equal(spec(NULL, ">= 1.0.1, < 2"), "spaclone>=1.0.1,<2")
  expect_error(spec("full; rm -rf"), "extras")
})

test_that("install_spaclone validates its method", {
  expect_error(install_spaclone(method = "pip"), "should be one of")
})

test_that("spaclone_available answers TRUE or FALSE", {
  ok <- spaclone_available()
  expect_type(ok, "logical")
  expect_length(ok, 1L)
})

test_that("the missing-Python message names install_spaclone()", {
  msg <- spaclone:::.no_spaclone_message("No module named 'spaclone'")
  expect_match(msg, "install_spaclone()", fixed = TRUE)
  expect_match(msg, "No module named 'spaclone'", fixed = TRUE)
  expect_identical(spaclone:::.no_spaclone_message(msg), msg)
})
