# spaclone 0.2.0

* Updated default `install_spaclone()` requirement to Python `spaclone >= 1.5.0`.
* Documented access to the new `spaclone 1.5.0` short-read and long-read adaptive preprocessing engine
  (`spc$pp$preprocess_short_read()`, `spc$pp$preprocess_long_read()`, `spc$pp$estimate_noise()`) and transparent
  external upstream backends (`spc$ext$backends`).

# spaclone 0.1.0

* First version: the R interface to the Python package spaclone (>= 1.0.1).
* `install_spaclone()` and `spaclone_available()` set up and check the Python side; `spc` is the Python package itself.
* `read_spatial()` reads files of the main spatial platforms, Seurat (v4 and v5) and SpatialExperiment objects and AIRR
  data frames.
* `run_trust()`, `hotspot_workflow()`, `lineage_workflow()`, `csr_dynamics()` and `threadfin_spatial()` return data
  frames and keep their Python objects (`py_object()`).
* `plot_spaclone()` draws any spaclone figure on the R graphics device; shortcuts for the flagship figures.
