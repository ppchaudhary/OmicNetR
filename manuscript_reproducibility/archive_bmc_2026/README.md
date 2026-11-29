# Archived: BMC Bioinformatics submission (2026) — superseded

These scripts and results accompanied a manuscript submitted to BMC Bioinformatics,
which was rejected. They are kept unchanged for transparency only and **should not be
used or cited**:

* `01_simulation_benchmark_and_figure2.R` labelled one arm "OmicNetR" and the other
  "mixOmics", but `OmicNetR::omic_scca()` is itself a wrapper around
  `mixOmics::spls(mode = "canonical")`. The benchmark therefore compared the same
  algorithm under two sparsity settings (keepX/keepY = 80/15 versus 20/20).
* `02_MC903_real_data_and_figure4.R` standardised all 35,682 genes without log
  transformation or filtering, and kept 30% of all features (10,705 genes and 4,553
  metabolomic features), so the model was not sparse.

The analyses for the current manuscript are in `../frontiers_bioinformatics_2026/`.
The original README of this folder is kept as `README_original.md`.
