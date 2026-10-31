test_that("run_trust returns the report's tables and keeps its Python object", {
  skip_if_no_spaclone()
  rep <- fixture("trust")
  expect_s3_class(rep, c("spaclone_trust", "spaclone_result"))
  expect_type(rep$verdict, "character")
  expect_match(rep$verdict, "Clone positions supported")
  expect_named(rep$status, c("overall", "molecule", "clone"))
  expect_s3_class(rep$tests, "data.frame")
  expect_true(all(c("test", "level", "locus", "observed", "chance", "p_value", "q_value", "verdict") %in% names(rep$tests)))
  expect_match(rep$methods, "Location trust was assessed")
  # the numbers are those of the Python report
  py_tests <- spaclone:::.frame(spaclone:::.py_method(py_object(rep), "tests"))
  expect_identical(rep$tests, py_tests)
  direct <- spc$run(fixture("chip"))
  expect_identical(rep$verdict, direct$verdict)
  expect_equal(rep$tests$p_value, spaclone:::.frame(spaclone:::.py_method(direct, "tests"))$p_value)
  # results pass to Python functions as their Python object
  expect_identical(reticulate::py_to_r(reticulate::r_to_py(rep)$verdict), rep$verdict)
  expect_output(print(rep), "trust report")
})

test_that("hotspot_workflow returns regions, the confirmatory test and the summary", {
  skip_if_no_spaclone()
  hot <- fixture("hot")
  expect_s3_class(hot, "spaclone_hotspots")
  expect_s3_class(hot$regions, "data.frame")
  expect_true(all(c("region_id", "csr_clone_p", "shm_clone_p", "gex_label") %in% names(hot$regions)))
  expect_s3_class(hot$summary, "data.frame")
  expect_identical(names(hot$summary), c("step", "item", "value", "note"))
  expect_type(hot$messages, "character")
  expect_match(paste(hot$messages, collapse = " "), "V alignments")
  expect_output(print(hot), "HotspotWorkflowResult")
})

test_that("lineage_workflow says what it needs when the contigs are missing", {
  skip_if_no_spaclone()
  expect_error(lineage_workflow(fixture("hot")), "sequence")
})

test_that("csr_dynamics runs the sciCSR chain and fluxes", {
  skip_if_no_spaclone()
  # the potential is constant within isotypes, so spaclone warns that the within-state null equals the data
  expect_warning(
    dyn <- csr_dynamics(fixture("hot"), states = "isotype", source = "IgM", target = "IgA",
                        flux_args = list(n_random = 10)),
    "LowPowerWarning"
  )
  expect_s3_class(dyn, "spaclone_csr_dynamics")
  expect_true(all(c("unit", "x_um", "y_um", "isotype", "csr_pot") %in% names(dyn$potential)))
  expect_true(all(dyn$potential$csr_pot >= 0 & dyn$potential$csr_pot <= 1))
  expect_true(all(c("from_state", "to_state", "net_flux", "p_value") %in% names(dyn$flux)))
  expect_identical(dyn$flux_summary$source, "IgM")
  expect_equal(unname(rowSums(dyn$transitions[-1])), rep(1, nrow(dyn$transitions)), tolerance = 1e-8)
  # states as a named vector (unit id -> state) give the same chain as the column
  states <- stats::setNames(dyn$potential$isotype, dyn$potential$unit)
  dyn2 <- csr_dynamics(fixture("hot"), states = states)
  expect_equal(dyn2$transitions[-1], dyn$transitions[-1])
  expect_null(dyn2$flux)
  expect_error(csr_dynamics(fixture("hot"), source = "IgM"), "both source and target")
  expect_output(print(dyn), "TransitionModel")
})

test_that("threadfin_spatial maps clone states to the tissue", {
  skip_if_no_py_module("threadfin")
  skip_on_cran()
  tf <- fixture("threadfin")
  expect_s3_class(tf, "spaclone_threadfin")
  expect_true(tf$summary$n_units > 0)
  expect_s3_class(tf$units, "data.frame")
  expect_true(all(c("x_um", "y_um", "clone_id", "clone_axis_1") %in% names(tf$units)))
})

test_that("py_object refuses non-results", {
  expect_error(py_object(list(1)), "not a spaclone result")
})
