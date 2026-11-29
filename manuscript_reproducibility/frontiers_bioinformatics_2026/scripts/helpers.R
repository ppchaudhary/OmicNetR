## helpers.R -- shared functions for the Frontiers in Bioinformatics supplement.
## Only exported OmicNetR functions are used for model fitting and edge construction.
suppressPackageStartupMessages({ library(OmicNetR); library(mixOmics) })

fit_quiet <- function(X, Y, ncomp, px, py)
  suppressMessages(omic_scca(X, Y, n_components = ncomp, penalty_X = px, penalty_Y = py))

edge_key <- function(e) paste(e$Gene, e$Metabolite, sep = "||")

## Correlation between the X and Y latent variables of each component
latent_cor <- function(fit) sapply(seq_len(ncol(fit$variates$X)),
  function(k) cor(fit$variates$X[, k], fit$variates$Y[, k]))

## Subsampling stability of component-1 edges.
## Each replicate refits on a random subsample (frac of samples, without replacement).
## Because the order of sparse components can change between subsamples when two
## components carry similar covariance, the subsample component whose X loadings best
## match the reference component 1 (largest |correlation|) is used, and its arbitrary
## sign is aligned to the reference. Edges are rebuilt with scca_to_network(), and each
## reference edge is counted as recovered if it reappears with the same sign.
edge_stability <- function(X, Y, ref_fit, ref_edges, px, py, tau,
                           B = 500, frac = 0.8, ncomp = 2, seed = 1) {
  set.seed(seed)
  n <- nrow(X); m <- floor(frac * n)
  ref_u <- ref_fit$loadings$X[, 1]
  hits <- matrix(0L, nrow(ref_edges), B)
  matched_comp <- integer(B); match_cor <- numeric(B)
  feat_x <- setNames(numeric(ncol(X)), colnames(X)); feat_y <- setNames(numeric(ncol(Y)), colnames(Y))
  keys <- edge_key(ref_edges)
  for (b in seq_len(B)) {
    idx <- sort(sample.int(n, m))
    fb <- fit_quiet(X[idx, ], Y[idx, ], ncomp, px, py)
    cc <- apply(fb$loadings$X, 2, function(u) cor(u, ref_u))
    k <- which.max(abs(cc)); matched_comp[b] <- k; match_cor[b] <- abs(cc[k])
    s <- sign(cc[k]); if (s == 0) s <- 1
    fb$loadings$X[, k] <- s * fb$loadings$X[, k]; fb$loadings$Y[, k] <- s * fb$loadings$Y[, k]
    feat_x <- feat_x + (fb$loadings$X[, k] != 0); feat_y <- feat_y + (fb$loadings$Y[, k] != 0)
    eb <- scca_to_network(fb, comp_select = k, weight_threshold = tau)
    kb <- edge_key(eb)
    m_i <- match(keys, kb)
    hits[, b] <- as.integer(!is.na(m_i) & sign(eb$Weight_Product[m_i]) == sign(ref_edges$Weight_Product))
  }
  ref_edges$Selection_Frequency <- rowMeans(hits)
  ref_edges$Stability <- cut(ref_edges$Selection_Frequency, c(-Inf, 0.5, 0.8, Inf),
                             labels = c("unstable (<0.5)", "intermediate (0.5-0.8)", "stable (>=0.8)"),
                             right = FALSE)
  list(edges = ref_edges, feat_x = feat_x / B, feat_y = feat_y / B,
       matched_comp = matched_comp, match_cor = match_cor)
}

## Permutation null for the component-1 latent-variable correlation:
## rows of Y are permuted relative to X, breaking all cross-omics pairing.
perm_latent_cor <- function(X, Y, px, py, P = 200, ncomp = 2, seed = 2) {
  set.seed(seed)
  vapply(seq_len(P), function(p) {
    fp <- fit_quiet(X, Y[sample.int(nrow(Y)), , drop = FALSE], ncomp, px, py)
    abs(latent_cor(fp)[1])
  }, numeric(1))
}

## Pairwise Pearson correlations with Benjamini-Hochberg FDR for all X-Y pairs
pairwise_fdr <- function(X, Y) {
  r <- cor(X, Y); n <- nrow(X)
  t <- r * sqrt((n - 2) / (1 - r^2)); p <- 2 * pt(-abs(t), df = n - 2)
  data.frame(Gene = rep(rownames(r), ncol(r)), Metabolite = rep(colnames(r), each = nrow(r)),
             r = as.vector(r), p = as.vector(p), FDR = p.adjust(as.vector(p), "BH"),
             stringsAsFactors = FALSE)
}
