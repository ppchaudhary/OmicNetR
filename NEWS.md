# OmicNetR 0.1.2

* Documentation: `omic_scca()` is now described accurately as sparse partial least
  squares in canonical mode fitted with `mixOmics::spls(mode = "canonical")`; the
  earlier description as penalised matrix decomposition sCCA (Witten et al. 2009)
  was incorrect and has been removed from DESCRIPTION, README, vignette and help pages.
* Bug fix: the `canonical_correlations` element returned by `omic_scca()` was `NULL`
  because it read a non-existent `spls()` element. It now holds the correlation
  between the X and Y latent variables of each component. New elements
  `explained_variance` (from `spls()$prop_expl_var`) and `keep` (number of variables
  kept per component) are added. Loadings and variates are unchanged.
* Documentation: `scca_to_network()` edges are products of component loadings, not
  pairwise correlations; `plot_pathway_circle()` performs no pathway mapping and its
  `pathway_db` argument is unused.
* Added unit tests confirming that `omic_scca()` reproduces `mixOmics::spls()`.
* Added runnable examples to the help pages of all exported functions.

# OmicNetR 0.1.1

* Initial CRAN release.
* Includes `align_omics()`, `omic_scca()`, `scca_to_network()`,
  `plot_bipartite_network()`, `plot_pathway_circle()`, `plot_correlation_heatmap()`
  and `generate_dummy_omics()`.
