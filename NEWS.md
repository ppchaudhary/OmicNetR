# OmicNetR 0.2.0

New functions (the checks used in the accompanying article):

* `scca_permutation_test()`: permutation null for the component-1 score correlation,
  and permutation-based thresholds for edge scores.
* `edge_stability()`: subsampling stability of edges, with component matching.
* `edge_recurrence()`: refits on new samples (e.g. an independent cohort) and reports
  which edges recur with the same sign.
* `project_scores()`: out-of-sample scores for new samples.
* `match_component()`: matches a component, and its sign, between two fits.
* `plot_scores()`: scatter plot of a component's X and Y sample scores by group.

Changes:

* `scca_to_network()` gains `measure = "structure"`, the product of the correlations
  of each variable with the other layer's sample score (scale-free, between -1 and 1).
  The default, `measure = "weight"`, is unchanged.
* `omic_scca()` also returns `weights` (identical to `loadings`; the vectors are PLS
  weight vectors, which mixOmics stores as loadings), the fitted `data`, and the column
  `center` and `scale` used by `project_scores()`.
* `plot_bipartite_network()` gains `layer_names` for the legend; the vertex attribute
  `type` is now logical, so `layout_type = "bipartite"` works (it failed with
  igraph >= 2.2).
* `align_omics()` now stops with the list of duplicated or missing sample identifiers,
  instead of silently keeping the first match.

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
