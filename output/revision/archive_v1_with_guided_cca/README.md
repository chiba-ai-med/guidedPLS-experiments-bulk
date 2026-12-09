# Archive: revision v1 (commit 602e829), including metadata-guided CCA

The guided-CCA baseline was dropped from the main comparison on 2026-12-09.
The guided-PLS, guided-CCA, and earlier `agg_pca` results are frozen here unchanged.
In v1, `agg_pca` meant the PCA of the guided-PLS input `[YX1, YX2]`. In v2 that analysis is renamed `agg_pca_yx`.
The CCA code stays in `src/revision_functions.R` (`fit_guided_cca`, `lw_tau`). The v1 outputs and code are also in git at 602e829.
Reason for dropping CCA: the simulation showed numerical problems, strong dependence on the regularisation parameter, and high computational cost (see guidedPLS-experiments-sim docs/revision_simulation_summary.md).
