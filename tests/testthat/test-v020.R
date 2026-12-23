make_fit <- function(seed = 1, n = 30) {
  set.seed(seed)
  d <- generate_dummy_omics(n_samples = n, n_genes = 60, n_metabolites = 20, n_linked = 5)
  list(d = d, fit = suppressMessages(omic_scca(d$X, d$Y, n_components = 2, penalty_X = 0.8, penalty_Y = 0.5)))
}

test_that("align_omics reports duplicated and missing sample IDs", {
  X <- matrix(1:6, 3, dimnames = list(c("a", "b", "a"), c("g1", "g2")))
  Y <- matrix(1:6, 3, dimnames = list(c("a", "b", "c"), c("m1", "m2")))
  expect_error(align_omics(X, Y), "Duplicated sample identifiers in X.*a")
  X2 <- X; rownames(X2) <- NULL
  expect_error(align_omics(X2, Y), "missing sample identifiers")
})

test_that("weights equal loadings and structure products are correlations", {
  skip_if_not_installed("mixOmics")
  m <- make_fit()
  expect_identical(m$fit$weights, m$fit$loadings)
  e <- scca_to_network(m$fit, 1, weight_threshold = 0, measure = "structure")
  expect_true(all(abs(e$Structure_Product) <= 1))
  expect_identical(attr(e, "measure"), "structure")
  g1 <- e$Gene[1]; m1 <- e$Metabolite[1]
  expect_equal(e$Structure_Product[1],
               cor(m$d$X[, g1], m$fit$variates$Y[, 1]) * cor(m$d$Y[, m1], m$fit$variates$X[, 1]))
})

test_that("plot_bipartite_network supports both layouts and layer names", {
  skip_if_not_installed("mixOmics")
  m <- make_fit()
  e <- scca_to_network(m$fit, 1, 0.05)
  pdf(NULL); on.exit(dev.off())
  g1 <- plot_bipartite_network(e, layer_names = c("Genus", "Metabolite"))
  g2 <- plot_bipartite_network(e, layout_type = "bipartite")
  expect_type(igraph::V(g2)$type, "logical")
  expect_setequal(unique(igraph::V(g1)$layer), c("Genus", "Metabolite"))
})

test_that("checks run and return the expected shapes", {
  skip_if_not_installed("mixOmics")
  m <- make_fit(n = 40)
  e <- scca_to_network(m$fit, 1, 0.05)
  st <- edge_stability(m$fit, e, B = 5, seed = 2)
  expect_true(all(st$Selection_Frequency >= 0 & st$Selection_Frequency <= 1))
  pt <- scca_permutation_test(m$fit, n_perm = 5, seed = 3)
  expect_length(pt$null, 5)
  expect_named(pt$threshold, c("weight", "structure"))
  same <- edge_recurrence(m$fit, e, m$d$X, m$d$Y)
  expect_equal(same$n_recur, nrow(e))
  pr <- project_scores(m$fit, m$d$X, m$d$Y)
  expect_equal(pr$t_X, unname(m$fit$variates$X[, 1]), tolerance = 1e-8)
  mc <- match_component(m$fit, m$fit, 1)
  expect_equal(mc$component, 1)
})
