test_that("omic_scca reproduces mixOmics::spls in canonical mode", {
  skip_if_not_installed("mixOmics")
  set.seed(42)
  d <- generate_dummy_omics(n_samples = 30, n_genes = 60, n_metabolites = 20, n_linked = 5)
  fit <- suppressMessages(omic_scca(d$X, d$Y, n_components = 2, penalty_X = 0.8, penalty_Y = 0.5))
  ref <- mixOmics::spls(d$X, d$Y, ncomp = 2, mode = "canonical",
                        keepX = c(12, 12), keepY = c(10, 10))
  expect_equal(fit$loadings$X, ref$loadings$X)
  expect_equal(fit$loadings$Y, ref$loadings$Y)
  expect_equal(unname(fit$canonical_correlations[1]),
               cor(ref$variates$X[, 1], ref$variates$Y[, 1]))
  expect_equal(fit$keep, list(X = 12, Y = 10))
})

test_that("scca_to_network edges are loading products", {
  skip_if_not_installed("mixOmics")
  set.seed(1)
  d <- generate_dummy_omics(n_samples = 30, n_genes = 60, n_metabolites = 20, n_linked = 5)
  fit <- suppressMessages(omic_scca(d$X, d$Y, n_components = 1, penalty_X = 0.8, penalty_Y = 0.5))
  e <- scca_to_network(fit, comp_select = 1, weight_threshold = 0)
  expect_equal(nrow(e), sum(fit$loadings$X[, 1] != 0) * sum(fit$loadings$Y[, 1] != 0))
  expect_equal(e$Weight_Product,
               unname(fit$loadings$X[e$Gene, 1] * fit$loadings$Y[e$Metabolite, 1]))
})
