test_that("spc reaches every Python function, with R numbers coerced", {
  skip_if_no_spaclone()
  expect_true(all(c("read", "run", "bcr", "pl", "sim", "tl") %in% names(spc)))
  expect_true("hotspot_atlas" %in% names(spc$pl))
  a <- spc$sim$synthetic_chip(rng = 0)
  b <- fixture("chip")
  expect_identical(a$air$clone_id, b$air$clone_id)
  expect_s3_class(a$air, "data.frame")
})

test_that("arguments take the types of the Python signature", {
  skip_if_no_spaclone()
  reticulate::py_run_string(paste(
    "from typing import Literal, Optional, Sequence",
    "def _spr_f(n: int, x: float, seed: 'RngLike' = None, k=3, names: Sequence[str] = ('a',),",
    "           which: 'str | Sequence[str]' = 'a', cols: 'Sequence[str] | Literal[\"all\"] | None' = None,",
    "           m: Optional[int] = None, z: 'float | None' = None):",
    "    return [type(v).__name__ for v in (n, x, seed, k, names, which, cols, m, z)]",
    "def _spr_apply(f, out):",
    "    return f(*out[0], **out[1])",
    sep = "\n"
  ))
  main <- reticulate::import_main(convert = FALSE)
  out <- spaclone:::.glue()$coerce_call(
    main$`_spr_f`, list(),
    reticulate::dict(n = 5, x = 2, seed = 0, k = 4, names = "b", which = "c", cols = "all", m = 7, z = 1)
  )
  types <- reticulate::py_to_r(main$`_spr_apply`(main$`_spr_f`, out))
  expect_identical(unlist(types), c("int", "float", "int", "int", "list", "str", "str", "int", "float"))
})
