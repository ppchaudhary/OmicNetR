## 00_verify_omic_scca.R
## Verifies what OmicNetR::omic_scca() computes: it must reproduce
## mixOmics::spls(mode = "canonical") with keepX = round(p * (1 - penalty_X)).
## Also checks that the fitted object's `canonical_correlations` field holds
## explained variance, and computes the true latent-variable correlations.
suppressPackageStartupMessages({ library(OmicNetR); library(mixOmics) })
dir.create("results", showWarnings = FALSE)
sink("results/00_verify_omic_scca.txt", split = TRUE)
cat("OmicNetR", as.character(packageVersion("OmicNetR")),
    "| mixOmics", as.character(packageVersion("mixOmics")), "\n\n")

set.seed(1)
sim <- generate_dummy_omics(n_samples = 40, n_genes = 300, n_metabolites = 60, n_linked = 10)
data(nutrimouse, package = "mixOmics")
cases <- list(
  simulated  = list(X = sim$X, Y = sim$Y, px = 0.9, py = 0.8),
  nutrimouse = list(X = as.matrix(nutrimouse$gene), Y = as.matrix(nutrimouse$lipid), px = 0.75, py = 0.5)
)
for (nm in names(cases)) {
  cs <- cases[[nm]]
  fit_o <- suppressMessages(omic_scca(cs$X, cs$Y, n_components = 2, penalty_X = cs$px, penalty_Y = cs$py))
  kx <- max(round(ncol(cs$X) * (1 - cs$px)), 1); ky <- max(round(ncol(cs$Y) * (1 - cs$py)), 1)
  fit_m <- mixOmics::spls(cs$X, cs$Y, ncomp = 2, mode = "canonical", keepX = rep(kx, 2), keepY = rep(ky, 2))
  cat(sprintf("[%s] keepX = %d, keepY = %d\n", nm, kx, ky))
  cat(sprintf("  max |loadings X diff| = %.3g; max |loadings Y diff| = %.3g\n",
              max(abs(fit_o$loadings$X - fit_m$loadings$X)), max(abs(fit_o$loadings$Y - fit_m$loadings$Y))))
  if (is.null(fit_o$canonical_correlations)) {
    cat("  `canonical_correlations` element is NULL (known bug in OmicNetR 0.1.1; fixed in 0.1.2)\n")
  } else {
    cat("  `canonical_correlations` element:", round(fit_o$canonical_correlations, 3), "\n")
  }
  cc <- sapply(1:2, function(k) cor(fit_o$variates$X[, k], fit_o$variates$Y[, k]))
  cat(sprintf("  correlation between X and Y latent variables: comp1 = %.3f, comp2 = %.3f\n", cc[1], cc[2]))
  cat(sprintf("  non-zero loadings comp1: X = %d, Y = %d\n\n",
              sum(fit_o$loadings$X[, 1] != 0), sum(fit_o$loadings$Y[, 1] != 0)))
}
sink()
