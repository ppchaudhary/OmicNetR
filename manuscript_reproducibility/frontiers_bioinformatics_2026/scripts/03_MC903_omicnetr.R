## 03_MC903_omicnetr.R -- OmicNetR on the MC903 ear-skin data (5 OA, 5 DIL), as a
## small-sample case study. Requires results/02_MC903_processed.rds.
source("scripts/helpers.R")
d <- readRDS("results/02_MC903_processed.rds")
al <- suppressMessages(align_omics(d$X, d$Y)); X <- al$X; Y <- al$Y
stopifnot(identical(rownames(X), rownames(d$Y_unnormalised)))
grp <- d$group
KX <- 50; KY <- 20
PX <- 1 - KX / ncol(X); PY <- 1 - KY / ncol(Y); TAU <- 0.05; NCOMP <- 2; P <- 1000

sink("results/03_MC903_summary.txt", split = TRUE)
cat(sprintf("Inputs after filtering: %d samples, %d genes, %d metabolomic features\n", nrow(X), ncol(X), ncol(Y)))
cat(sprintf("omic_scca(n_components = %d, penalty_X = %.4f, penalty_Y = %.4f) -> keepX = %d, keepY = %d\n",
            NCOMP, PX, PY, KX, KY))
fit <- fit_quiet(X, Y, NCOMP, PX, PY)
saveRDS(fit, "results/03_MC903_fit.rds")
lc <- latent_cor(fit)
cat(sprintf("latent-variable correlation: comp1 = %.3f, comp2 = %.3f\n", lc[1], lc[2]))

null_cc <- perm_latent_cor(X, Y, PX, PY, P = P, seed = 21)
p_perm <- (1 + sum(null_cc >= abs(lc[1]))) / (P + 1)
cat(sprintf("Permutation null (%d): median = %.3f, 95th pct = %.3f, max = %.3f; observed = %.3f; p = %.3f\n",
            P, median(null_cc), quantile(null_cc, .95), max(null_cc), abs(lc[1]), p_perm))
write.csv(data.frame(null_comp1_cor = null_cc), "results/03_MC903_permutation_null.csv", row.names = FALSE)

edges <- scca_to_network(fit, comp_select = 1, weight_threshold = TAU)
cat(sprintf("Edges at weight_threshold = %.2f: %d (positive %d, negative %d)\n",
            TAU, nrow(edges), sum(edges$Weight_Product > 0), sum(edges$Weight_Product < 0)))

## All 45 subsamples of size 8 (exhaustive leave-two-out)
combs <- combn(nrow(X), 8)
ref_u <- fit$loadings$X[, 1]; keys <- edge_key(edges)
hits <- matrix(0L, nrow(edges), ncol(combs)); swapped <- logical(ncol(combs))
for (b in seq_len(ncol(combs))) {
  idx <- combs[, b]
  fb <- fit_quiet(X[idx, ], Y[idx, ], NCOMP, PX, PY)
  cc <- apply(fb$loadings$X, 2, function(u) cor(u, ref_u)); k <- which.max(abs(cc)); swapped[b] <- k != 1
  s <- sign(cc[k]); fb$loadings$X[, k] <- s * fb$loadings$X[, k]; fb$loadings$Y[, k] <- s * fb$loadings$Y[, k]
  eb <- scca_to_network(fb, comp_select = k, weight_threshold = TAU)
  m_i <- match(keys, edge_key(eb))
  hits[, b] <- as.integer(!is.na(m_i) & sign(eb$Weight_Product[m_i]) == sign(edges$Weight_Product))
}
edges$Selection_Frequency <- rowMeans(hits)
edges$Stability <- cut(edges$Selection_Frequency, c(-Inf, .5, .8, Inf),
  labels = c("unstable (<0.5)", "intermediate (0.5-0.8)", "stable (>=0.8)"), right = FALSE)
cat(sprintf("\nStability over all %d leave-two-out subsamples:\n", ncol(combs))); print(table(edges$Stability))
cat(sprintf("  max edge selection frequency = %.2f; median = %.2f; component order swapped in %d of %d subsamples\n",
            max(edges$Selection_Frequency), median(edges$Selection_Frequency), sum(swapped), ncol(combs)))

pw <- pairwise_fdr(X, Y)
edges <- merge(edges, pw, by = c("Gene", "Metabolite"), all.x = TRUE, sort = FALSE)
edges <- edges[order(-abs(edges$Weight_Product)), ]
cat(sprintf("\nPairwise Pearson + BH over all %d gene-feature pairs: %d at FDR < 0.05; network edges at FDR < 0.05: %d of %d\n",
            nrow(pw), sum(pw$FDR < 0.05), sum(edges$FDR < 0.05), nrow(edges)))
write.csv(edges, "results/03_MC903_edges.csv", row.names = FALSE)

## Group association (exploratory; component sign is arbitrary, no orientation applied)
sc <- data.frame(Sample = rownames(X), Group = grp, X_score = fit$variates$X[, 1], Y_score = fit$variates$Y[, 1])
write.csv(sc, "results/03_MC903_comp1_scores.csv", row.names = FALSE)
for (v in c("X_score", "Y_score")) {
  w <- wilcox.test(sc[[v]] ~ sc$Group, exact = TRUE)
  cat(sprintf("Comp-1 %s by group: DIL mean = %.2f, OA mean = %.2f; Wilcoxon exact p = %.3f\n",
              v, mean(sc[[v]][grp == "DIL"]), mean(sc[[v]][grp == "OA"]), w$p.value))
}

## Normalisation sensitivity: does component 1 track sample loading/dilution?
fit_raw <- fit_quiet(X, d$Y_unnormalised[rownames(X), ], NCOMP, PX, PY)
lti <- d$log_total_intensity[rownames(X)]
cat("\nNormalisation sensitivity (metabolomic comp-1 score vs log2 total ion intensity of the raw file):\n")
cat(sprintf("  without sample normalisation: |r| = %.2f\n", abs(cor(fit_raw$variates$Y[, 1], lti))))
cat(sprintf("  with PQN normalisation:       |r| = %.2f\n", abs(cor(fit$variates$Y[, 1], lti))))
cat(sprintf("  overlap of selected metabolomic features (comp 1), raw vs PQN: %d of %d\n",
            length(intersect(names(which(fit_raw$loadings$Y[,1] != 0)), names(which(fit$loadings$Y[,1] != 0)))), KY))
sink()
