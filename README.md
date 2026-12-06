Claude (Anthropic) develops, tests and pushes all code in this repository, and keeps it up to date as its dependencies change.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/Reynold4k/spaclone/main/docs/_static/overview_dark.png">
    <source media="(prefers-color-scheme: light)" srcset="https://raw.githubusercontent.com/Reynold4k/spaclone/main/docs/_static/overview_light.png">
    <img src="https://raw.githubusercontent.com/Reynold4k/spaclone/main/docs/_static/overview_light.png" width="100%" alt="spaclone overview: reading spatial transcriptome and receptor files, QC, the trust report, CSR and SHM hotspot maps, the hotspot atlas with each region's transcriptome identity, CSR potential and flow, lineage trees on tissue, clone states, clone maps and the integrated packages.">
  </picture>
</p>

<h1 align="center">spaclone for R</h1>

<p align="center"><b>Spatial BCR and TCR analysis from R: files, Seurat or SpatialExperiment in, data frames and figures out, every position checked against random placement</b></p>

<p align="center">
  <a href="https://github.com/Reynold4k/spacloneR/actions/workflows/R-CMD-check.yaml"><img src="https://img.shields.io/github/actions/workflow/status/Reynold4k/spacloneR/R-CMD-check.yaml?branch=main&style=flat-square&label=R-CMD-check" alt="R-CMD-check"></a>
  <a href="https://pypi.org/project/spaclone/"><img src="https://img.shields.io/pypi/v/spaclone?style=flat-square&color=2a78d6&label=spaclone%20(Python)" alt="spaclone on PyPI"></a>
  <a href="https://github.com/Reynold4k/spacloneR/blob/main/LICENSE.md"><img src="https://img.shields.io/badge/licence-MIT-2a78d6?style=flat-square" alt="MIT licence"></a>
</p>

<p align="center"><sub>The R interface to the Python package <a href="https://github.com/Reynold4k/spaclone">spaclone</a>. Every analysis runs in spaclone itself through reticulate, so the numbers are those of the Python package.</sub></p>

## Get started

```r
install.packages("remotes")
remotes::install_github("Reynold4k/spacloneR")
spaclone::install_spaclone()     # once: a Python environment "r-spaclone" with spaclone from PyPI
```

Restart R, then two files of one section give the answers:

```r
library(spaclone)

sa  <- read_spatial("section.h5ad", "airr_rearrangement.tsv")
rep <- run_trust(sa)              # can receptor positions be trusted?
rep$verdict
hot <- hotspot_workflow(sa)       # CSR and SHM hotspots, their overlap regions, the transcriptome of each
hot$regions
plot_hotspot_atlas(hot)           # the flagship figure
trees <- lineage_workflow(hot)    # lineage trees with every tip on the tissue
plot_lineage_tree(trees)
```

On the StereoIR mouse spleen (Stereo-seq bins with TRUST4 contigs) these lines find 12 CSR and 8 SHM hotspots and 3
regions where they overlap, each an area of antibody-secreting cells (ASC: plasmablasts and plasma cells) by its
transcriptome: the numbers of the Python package, table for table.

## Seurat and SpatialExperiment

```r
sa <- read_spatial(seurat_obj, "airr_rearrangement.tsv")      # counts, metadata and the image's coordinates
sa <- read_spatial(spe, airr_df, unit_um = 1)                  # a SpatialExperiment and an AIRR data frame
```

Seurat objects (v4 and v5) give their raw counts, metadata and the coordinates of their image (or of a reduction, or
two metadata columns: `spatial =`); a SpatialExperiment gives `counts()`, `colData()` and `spatialCoords()`. They are
converted directly (sparse counts, data frames), without SeuratDisk or zellkonverter. Coordinate units follow the
Python rule: decided only from technology facts (Visium scale factors with the spot array, Stereo-seq coordinate ids,
stereopy metadata, Xenium tables); otherwise `read_spatial()` stops and asks for `unit_um`, the micrometres per
coordinate unit. Files of any platform spaclone reads (h5ad, Space Ranger Visium and Visium HD, Xenium, Stereo-seq
GEF / GEM, Slide-seq, SpatialData; AIRR from Cell Ranger, TRUST4, IgBLAST, MiXCR, scirpy, Dandelion, ...) go straight
to the Python reader.

## What you get

| Function | Runs | Returns |
|---|---|---|
| `read_spatial()` | `spaclone.read` | the section: `$air` (receptor records), `$gex`, `$meta` |
| `run_trust()` | `spaclone.run` | `verdict`, `tests` (observed, chance, p, BH q per test), `methods` |
| `hotspot_workflow()` | `bcr.hotspot_workflow` | `regions` with clone-level p and GEX label, `csr_shm_clone`, `summary` |
| `lineage_workflow()` | `bcr.lineage_workflow` | `drawn`, `selection`, `tips` and `clones` per grouping |
| `csr_dynamics()` | sciCSR: `bcr.csr_potential`, `tl.transition_model`, `tl.tpt_flux` | `potential`, `transitions`, `flux` |
| `threadfin_spatial()` | `ext.threadfin.run` | Threadfin clone states per spot: `units`, `clones`, `summary` |
| `plot_spaclone()` | any `spaclone.pl` function | the figure on the R device, as a PNG or as a raster |

Shortcuts draw the flagship figures: `plot_hotspot_atlas()`, `plot_csr_map()`, `plot_lineage_tree()`,
`plot_csr_flow()`, `plot_clone_map()`, `plot_clone_state_map()`. Each result keeps its Python object
(`py_object()`), and results pass to Python functions as they are.

## The whole Python package

`spc` is spaclone itself, loaded on first use: every function of the
[Python API](https://github.com/Reynold4k/spaclone/tree/main/docs) is one `$` away, and whole numbers reach integer
arguments as integers.

```r
sa <- spc$sim$synthetic_chip(rng = 0)          # a synthetic section with known truth
spc$io$sniff("airr_rearrangement.tsv")         # what a file is, and what must still be given
sr <- spc$pp$preprocess_short_read(sa, adaptive = TRUE)          # short-read adaptive cleaning (v1.5.0)
lr <- spc$pp$preprocess_long_read(raw_lr, technology = "r2c2")   # long-read adaptive denoising (v1.5.0)
spc$ext$backends$available_backends()                            # pass-through IgBLAST / SIRUP / LongAIRR / TRUST4
```
spc$pl$lineage_gallery(trees, "lineages")      # one figure per lineage tree, and an index table
```

## Python environment

`install_spaclone()` makes a virtual environment (conda when no Python 3.11 or newer is found) and installs spaclone
with pip; `install_spaclone(extras = "full")` adds every package spaclone integrates (Threadfin, sciCSR backends,
scirpy, squidpy, Dandelion, ...). To use a Python you manage yourself, set `RETICULATE_PYTHON` to it before the first
spaclone call. `spaclone_available()` says whether spaclone loads.

## Learn more

* `vignette("spaclone")`: the flagship calls from R on a synthetic section, no download needed.
* [spaclone documentation](https://github.com/Reynold4k/spaclone/tree/main/docs) and
  [tutorials](https://github.com/Reynold4k/spaclone/tree/main/docs/tutorials): the methods, every function and the
  analyses in depth.

## How to cite

Please cite spaclone as in its [CITATION.cff](https://github.com/Reynold4k/spaclone/blob/main/CITATION.cff), and the
packages you use through it ([docs/citing.md](https://github.com/Reynold4k/spaclone/blob/main/docs/citing.md)).

## Licence

MIT, see [LICENSE.md](LICENSE.md). Credits: Chen Zhu (@Reynold4k) and Claude Opus 5.5 (Anthropic).
