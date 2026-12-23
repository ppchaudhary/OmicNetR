## 04_IBD_omicnetr.R -- OmicNetR on gut microbiome (genera) and stool metabolome data from
## Franzosa et al. (2019): discovery cohort PRISM (n = 155) and independent validation
## cohort (n = 65; Netherlands). Inputs are produced by 04a_IBD_prepare_inputs.R.
source("scripts/helpers.R")
dir.create("results", showWarnings = FALSE)
rdm <- function(f) as.matrix(read.csv(f, row.names = 1, check.names = FALSE))
G <- rdm("data/IBD_genera_relab.csv"); M <- rdm("data/IBD_metabolites_named.csv")
meta <- read.csv("data/IBD_metadata.csv", stringsAsFactors = FALSE); rownames(meta) <- meta$Sample
stopifnot(identical(rownames(G), meta$Sample), identical(rownames(M), meta$Sample))
disc <- meta$Cohort == "PRISM"; val <- meta$Cohort == "Validation"

sink("results/04_IBD_summary.txt", split = TRUE)
cat(sprintf("Samples: discovery (PRISM) = %d [%s]; validation = %d [%s]\n",
            sum(disc), paste(names(table(meta$Study.Group[disc])), table(meta$Study.Group[disc]), collapse = ", "),
            sum(val), paste(names(table(meta$Study.Group[val])), table(meta$Study.Group[val]), collapse = ", ")))

## ---------------- Input checks ----------------
cat("\nInput checks\n")
cat(sprintf("  genera: relative abundances, row sums %.3f-%.3f over the %d genera supplied (subset of all genera)\n",
            min(rowSums(G)), max(rowSums(G)), ncol(G)))
cat(sprintf("  metabolites: %d named features; sample totals of the full resource matrix are constant (total-signal normalised upstream)\n", ncol(M)))
pos <- M[, colSums(M > 0) == nrow(M), drop = FALSE]; lg <- log(pos)
sf <- exp(apply(lg - colMeans(lg)[col(lg)], 1, median))
cat(sprintf("  median-of-ratios size factors on %d named features detected in all samples: %.2f-%.2f (IQR %.2f-%.2f)\n",
            ncol(pos), min(sf), max(sf), quantile(sf, .25), quantile(sf, .75)))

## ---------------- Preprocessing (filters chosen on the discovery cohort only) ----------------
keep_g <- colMeans(G[disc, ] > 0) >= 0.25 & colMeans(G[disc, ]) >= 1e-4
Gk <- G[, keep_g]
## pseudocount 1e-6 (about the detection limit of relative abundances); see the sensitivity
## analysis at the end of this script for the effect of a much smaller pseudocount
PC <- 1e-6
clr <- function(m, pc = PC) { l <- log(m + pc); l - rowMeans(l) }
Xall <- clr(Gk)
keep_m <- colMeans(M[disc, ] > 0) >= 0.8
## half-minimum imputation with the minimum taken from PRISM only, applied to both cohorts
half_min <- apply(M[disc, keep_m], 2, function(z) min(z[z > 0]) / 2)
Mk <- M[, keep_m]
for (j in seq_len(ncol(Mk))) Mk[Mk[, j] == 0, j] <- half_min[j]
Yall <- log2(Mk)
cat(sprintf("\nPreprocessing: %d genera (prevalence >= 25%% and mean relative abundance >= 1e-4 in PRISM), CLR with pseudocount %.2g\n",
            ncol(Xall), PC))
cat(sprintf("               %d named metabolite features (detected in >= 80%% of PRISM samples), half-minimum imputation, log2\n", ncol(Yall)))

X <- Xall[disc, ]; Y <- Yall[disc, ]
al <- suppressMessages(align_omics(X, Y)); X <- al$X; Y <- al$Y
KX <- 25; KY <- 25; PX <- 1 - KX / ncol(X); PY <- 1 - KY / ncol(Y); TAU <- 0.05; NCOMP <- 2
B <- 500; P <- 1000

fit <- fit_quiet(X, Y, NCOMP, PX, PY)
saveRDS(fit, "results/04_IBD_fit.rds")
lc <- latent_cor(fit)
cat(sprintf("\nModel (PRISM): omic_scca(n_components = %d, penalty_X = %.4f, penalty_Y = %.4f) -> keepX = %d, keepY = %d\n",
            NCOMP, PX, PY, KX, KY))
cat(sprintf("  latent-variable correlation: comp1 = %.3f, comp2 = %.3f\n", lc[1], lc[2]))

null_cc <- perm_latent_cor(X, Y, PX, PY, P = P, seed = 31)
p_perm <- (1 + sum(null_cc >= abs(lc[1]))) / (P + 1)
cat(sprintf("Permutation null (%d): median = %.3f, 95th pct = %.3f, max = %.3f; observed = %.3f; p = %.4f\n",
            P, median(null_cc), quantile(null_cc, .95), max(null_cc), abs(lc[1]), p_perm))
write.csv(data.frame(null_comp1_cor = null_cc), "results/04_IBD_permutation_null.csv", row.names = FALSE)

edges <- scca_to_network(fit, comp_select = 1, weight_threshold = TAU)
cat(sprintf("Edges at weight_threshold = %.2f: %d of %d possible (positive %d, negative %d)\n",
            TAU, nrow(edges), KX * KY, sum(edges$Weight_Product > 0), sum(edges$Weight_Product < 0)))

st <- edge_stability(X, Y, fit, edges, PX, PY, TAU, B = B, frac = 0.8, ncomp = NCOMP, seed = 41)
E <- st$edges
cat(sprintf("\nSubsampling stability (%d x 80%% subsamples):\n", B)); print(table(E$Stability))
cat(sprintf("  component order swapped in %.1f%% of subsamples; median |weight correlation| with reference = %.2f\n",
            100 * mean(st$matched_comp != 1), median(st$match_cor)))

pw <- pairwise_fdr(X, Y)
E <- merge(E, pw, by = c("Gene", "Metabolite"), all.x = TRUE, sort = FALSE)
names(E)[names(E) == "Gene"] <- "Genus"
sig <- pw[pw$FDR < 0.05, ]
in_net <- edge_key(sig) %in% paste(E$Genus, E$Metabolite, sep = "||")
cat(sprintf("\nPairwise Pearson + BH (PRISM): %d of %d genus-metabolite pairs at FDR < 0.05\n", nrow(sig), nrow(pw)))
cat(sprintf("  network edges also FDR < 0.05: %d of %d; sign agreement with r: %d of %d\n",
            sum(E$FDR < 0.05), nrow(E), sum(sign(E$Weight_Product) == sign(E$r)), nrow(E)))
cat(sprintf("  FDR-significant pairs NOT in the network: %d\n", sum(!in_net)))
sel_x <- names(which(fit$loadings$X[, 1] != 0)); sel_y <- names(which(fit$loadings$Y[, 1] != 0))
R <- cor(X[, sel_x], Y[, sel_y]); U <- outer(fit$loadings$X[sel_x, 1], fit$loadings$Y[sel_y, 1])
cat(sprintf("  correlation between pairwise r and weight product over all %d selected pairs: %.2f\n", length(R), cor(as.vector(R), as.vector(U))))

## ---------------- Biology of component 1 (discovery) ----------------
g <- factor(meta[rownames(X), "Study.Group"], levels = c("Control", "UC", "CD"))
sc <- data.frame(Sample = rownames(X), Cohort = "PRISM", Group = g, X_score = fit$variates$X[, 1], Y_score = fit$variates$Y[, 1],
                 Calprotectin = meta[rownames(X), "Fecal.Calprotectin"])
cat("\nComponent-1 scores by group (PRISM):\n")
print(round(sapply(split(sc[, c("X_score", "Y_score")], g), colMeans), 2))
cat(sprintf("  Kruskal-Wallis: microbial score p = %.2g; metabolomic score p = %.2g\n",
            kruskal.test(sc$X_score ~ g)$p.value, kruskal.test(sc$Y_score ~ g)$p.value))
ok <- !is.na(sc$Calprotectin)
ct <- cor.test(sc$X_score[ok], sc$Calprotectin[ok], method = "spearman", exact = FALSE)
cat(sprintf("  Spearman rho (microbial score, faecal calprotectin), n = %d: %.2f, p = %.2g\n", sum(ok), ct$estimate, ct$p.value))
lx <- sort(fit$loadings$X[sel_x, 1]); ly <- sort(fit$loadings$Y[sel_y, 1])
cat("\nComponent-1 genus weights:\n"); print(round(lx, 3))
cat("\nComponent-1 metabolite weights:\n"); print(round(ly, 3))

## ---------------- Independent validation cohort ----------------
## (a) out-of-sample latent correlation: validation data are centred and scaled with the
##     discovery means and SDs (as spls() does) and projected on the discovery weights.
Xv <- Xall[val, colnames(X)]; Yv <- Yall[val, colnames(Y)]
zs <- function(new, ref) sweep(sweep(new, 2, colMeans(ref)), 2, apply(ref, 2, sd), "/")
tv <- zs(Xv, X) %*% fit$loadings$X[, 1]; uv <- zs(Yv, Y) %*% fit$loadings$Y[, 1]
oos <- cor.test(tv, uv)
saveRDS(list(X = X, Y = Y, Xv = Xv, Yv = Yv, group = setNames(meta$Study.Group, meta$Sample)),
        "results/04_IBD_inputs.rds")
cat(sprintf("\nValidation cohort (n = %d), discovery weights applied to new samples:\n", nrow(Xv)))
cat(sprintf("  out-of-sample correlation of component-1 scores = %.3f (95%% CI %.2f-%.2f), p = %.2g\n",
            oos$estimate, oos$conf.int[1], oos$conf.int[2], oos$p.value))
gv <- factor(meta[rownames(Xv), "Study.Group"], levels = c("Control", "UC", "CD"))
cat(sprintf("  projected microbial score by group: %s; Kruskal-Wallis p = %.2g\n",
            paste(names(tapply(tv, gv, mean)), round(tapply(tv, gv, mean), 2), collapse = ", "),
            kruskal.test(as.vector(tv) ~ gv)$p.value))
sc <- rbind(sc, data.frame(Sample = rownames(Xv), Cohort = "Validation", Group = gv, X_score = as.vector(tv), Y_score = as.vector(uv),
                           Calprotectin = meta[rownames(Xv), "Fecal.Calprotectin"]))
write.csv(sc, "results/04_IBD_comp1_scores.csv", row.names = FALSE)
## (b) replication of the underlying pairwise correlations in the validation cohort
##     (this tests the correlations behind the edges, not the network; see 06_reviewer_checks.R
##     for network-level edge recurrence)
rv <- mapply(function(a, b) cor(Xv[, a], Yv[, b]), E$Genus, E$Metabolite)
pv <- mapply(function(a, b) cor.test(Xv[, a], Yv[, b])$p.value, E$Genus, E$Metabolite)
E$r_validation <- rv; E$FDR_validation <- p.adjust(pv, "BH")
E$Replicated <- sign(E$r_validation) == sign(E$Weight_Product) & E$FDR_validation < 0.05
cat(sprintf("  edges with the same sign of pairwise r in validation: %d of %d; same sign and FDR < 0.05 (BH over edges): %d\n",
            sum(sign(E$r_validation) == sign(E$Weight_Product)), nrow(E), sum(E$Replicated)))
cat("  replication by stability class (same sign and FDR < 0.05):\n")
print(tapply(E$Replicated, E$Stability, function(z) sprintf("%d/%d", sum(z), length(z))))
## (c) refit on the validation cohort alone and compare selected variables
fv <- fit_quiet(Xv, Yv, NCOMP, PX, PY)
cv <- apply(fv$loadings$X, 2, function(u) cor(u, fit$loadings$X[, 1])); kv <- which.max(abs(cv))
ov_x <- length(intersect(sel_x, names(which(fv$loadings$X[, kv] != 0))))
ov_y <- length(intersect(sel_y, names(which(fv$loadings$Y[, kv] != 0))))
cat(sprintf("  independent refit on validation: matching component %d (|weight correlation| %.2f); selected genera shared %d/%d, metabolites %d/%d\n",
            kv, abs(cv[kv]), ov_x, KX, ov_y, KY))
## expected overlap by chance
cat(sprintf("  overlap expected by chance: genera %.1f, metabolites %.1f\n", KX^2 / ncol(X), KY^2 / ncol(Y)))

E <- E[order(-abs(E$Weight_Product)), ]
write.csv(E, "results/04_IBD_edges.csv", row.names = FALSE)

## ---------------- Sensitivity to preprocessing choices ----------------
cat("\nSensitivity (discovery fit and independent validation refit):\n")
sens <- do.call(rbind, lapply(list(c(0.25, 1e-6), c(0.50, 1e-6), c(0.25, min(Gk[disc, ][Gk[disc, ] > 0]) / 2)), function(cfg) {
  kg <- colMeans(G[disc, ] > 0) >= cfg[1] & colMeans(G[disc, ]) >= 1e-4
  Xa <- clr(G[, kg], cfg[2]); Xd <- Xa[disc, ]; Xw <- Xa[val, ]
  f <- fit_quiet(Xd, Y, NCOMP, 1 - KX / ncol(Xd), PY)
  fw <- fit_quiet(Xw, Yv, NCOMP, 1 - KX / ncol(Xd), PY)
  cw <- apply(fw$loadings$X, 2, function(u) cor(u, f$loadings$X[, 1])); k <- which.max(abs(cw))
  sx <- names(which(f$loadings$X[, 1] != 0)); sy <- names(which(f$loadings$Y[, 1] != 0))
  data.frame(prevalence = cfg[1], pseudocount = signif(cfg[2], 2), genera = ncol(Xd),
             comp1_cor = round(latent_cor(f)[1], 3),
             KW_p_groups = signif(kruskal.test(f$variates$X[, 1] ~ g)$p.value, 2),
             genera_shared_with_main = length(intersect(sx, sel_x)),
             val_refit_component = k, val_refit_weight_cor = round(abs(cw[k]), 2),
             val_refit_genera_shared = length(intersect(sx, names(which(fw$loadings$X[, k] != 0)))),
             val_refit_metabolites_shared = length(intersect(sy, names(which(fw$loadings$Y[, k] != 0)))))
}))
print(sens, row.names = FALSE)
write.csv(sens, "results/04_IBD_sensitivity.csv", row.names = FALSE)
cat("\nTop 15 edges:\n")
print(head(E[, c("Genus", "Metabolite", "Weight_Product", "Selection_Frequency", "r", "FDR", "r_validation", "Replicated")], 15), row.names = FALSE)
sink()
