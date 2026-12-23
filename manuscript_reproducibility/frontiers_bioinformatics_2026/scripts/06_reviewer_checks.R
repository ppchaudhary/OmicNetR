## 06_reviewer_checks.R -- checks added in revision (OmicNetR >= 0.2.0):
## (A) scale of weight products under unit-norm weights; (B) threshold sensitivity;
## (C) permutation-based edge thresholds; (D) weight product vs structure-correlation
## product; (E) network-level edge recurrence in the independent IBD validation cohort,
## against a permutation null and against the top-|r| pairwise baseline; (F) scores by group.
## Requires results of 01, 03 and 04.
source("scripts/helpers.R")
stopifnot(packageVersion("OmicNetR") >= "0.2.0")
data(nutrimouse, package = "mixOmics")
fits <- list(nutrimouse = readRDS("results/01_nutrimouse_fit.rds"),
             MC903 = readRDS("results/03_MC903_fit.rds"),
             IBD = readRDS("results/04_IBD_fit.rds"))
ibd <- readRDS("results/04_IBD_inputs.rds")
mc <- readRDS("results/02_MC903_processed.rds")
TAU <- 0.05; TAUS <- c(0.02, 0.03, 0.04, 0.05, 0.06, 0.08, 0.10)
sel <- function(f) c(X = sum(f$weights$X[, 1] != 0), Y = sum(f$weights$Y[, 1] != 0))

sink("results/06_reviewer_checks.txt", split = TRUE)
cat(sprintf("OmicNetR %s\n", packageVersion("OmicNetR")))

## ---------------- (A) scale of the weight products ----------------
cat("\n(A) Scale of weight products (unit-norm weights)\n")
A <- do.call(rbind, lapply(names(fits), function(nm) {
  f <- fits[[nm]]; k <- sel(f); e <- scca_to_network(f, 1, 0)
  data.frame(dataset = nm, kX = k[["X"]], kY = k[["Y"]], pairs = nrow(e),
             inv_sqrt_kXkY = round(1 / sqrt(k[["X"]] * k[["Y"]]), 4),
             median_abs_w = round(median(abs(e$Weight_Product)), 4),
             max_abs_w = round(max(abs(e$Weight_Product)), 4),
             edges_tau005 = sum(abs(e$Weight_Product) >= TAU))
}))
print(A, row.names = FALSE)
write.csv(A, "results/06_A_weight_scale.csv", row.names = FALSE)

## Non-sparse check of the theory: with all variables kept, the X weights are proportional to
## cor(x_i, t_Y) (standardised data); sparsity shrinks them (soft-thresholding).
Xn <- as.matrix(nutrimouse$gene); Yn <- as.matrix(nutrimouse$lipid)
rownames(Xn) <- rownames(Yn) <- paste0("M", seq_len(nrow(Xn)))
full <- suppressMessages(omic_scca(Xn, Yn, n_components = 1, penalty_X = 0, penalty_Y = 0))
rx <- cor(Xn, full$variates$Y[, 1])
cat(sprintf("  nutrimouse, no sparsity: cor(u_i, cor(x_i, t_Y)) = %.4f\n", cor(full$weights$X[, 1], rx)))
fs <- fits$nutrimouse; s1 <- fs$weights$X[, 1] != 0
cat(sprintf("  nutrimouse, sparse fit (selected genes): cor(u_i, cor(x_i, t_Y)) = %.4f\n",
            cor(fs$weights$X[s1, 1], cor(fs$data$X[, s1], fs$variates$Y[, 1]))))

## ---------------- (B) threshold sensitivity ----------------
cat("\n(B) Threshold sensitivity: edges and stability at each tau\n")
mc_sub <- combn(nrow(fits$MC903$data$X), nrow(fits$MC903$data$X) - 2)
Bres <- do.call(rbind, lapply(names(fits), function(nm) do.call(rbind, lapply(TAUS, function(t) {
  f <- fits[[nm]]; e <- scca_to_network(f, 1, t)
  if (nrow(e) == 0) return(data.frame(dataset = nm, tau = t, edges = 0, stable = 0, intermediate = 0, unstable = 0, recur_validation = NA))
  st <- if (nm == "MC903") OmicNetR::edge_stability(f, e, 1, t, subsets = mc_sub) else OmicNetR::edge_stability(f, e, 1, t, B = 200, seed = 61)
  rec <- if (nm == "IBD") edge_recurrence(f, e, ibd$Xv, ibd$Yv, 1, t)$n_recur else NA
  tb <- table(st$Stability)
  data.frame(dataset = nm, tau = t, edges = nrow(e), stable = tb[["stable (>=0.8)"]],
             intermediate = tb[["intermediate (0.5-0.8)"]], unstable = tb[["unstable (<0.5)"]],
             recur_validation = rec)
}))))
print(Bres, row.names = FALSE)
write.csv(Bres, "results/06_B_threshold_sensitivity.csv", row.names = FALSE)

## ---------------- (C) permutation-based thresholds ----------------
cat("\n(C) Permutation null (1000 permutations of Y rows): latent correlation and edge-score maxima\n")
perm <- lapply(setNames(names(fits), names(fits)), function(nm) scca_permutation_test(fits[[nm]], n_perm = 1000, seed = 51))
C <- do.call(rbind, lapply(names(fits), function(nm) {
  p <- perm[[nm]]; f <- fits[[nm]]
  e <- scca_to_network(f, 1, 0, measure = "structure")
  data.frame(dataset = nm, latent_cor = round(p$observed, 3), p_value = signif(p$p_value, 3),
             tau_weight_perm95 = round(p$threshold[["weight"]], 4),
             edges_weight_perm = sum(abs(e$Weight_Product) >= p$threshold[["weight"]]),
             tau_structure_perm95 = round(p$threshold[["structure"]], 3),
             edges_structure_perm = sum(abs(e$Structure_Product) >= p$threshold[["structure"]]))
}))
print(C, row.names = FALSE)
write.csv(C, "results/06_C_permutation_thresholds.csv", row.names = FALSE)
saveRDS(perm, "results/06_permutation_tests.rds")

## ---------------- (D) weight product vs structure-correlation product ----------------
cat("\n(D) Weight product vs structure-correlation product (all selected pairs, component 1)\n")
D <- do.call(rbind, lapply(names(fits), function(nm) {
  e <- scca_to_network(fits[[nm]], 1, 0, measure = "structure"); p <- perm[[nm]]
  ew <- abs(e$Weight_Product) >= TAU; es <- abs(e$Structure_Product) >= p$threshold[["structure"]]
  r_top <- rank(-abs(e$Weight_Product)) <= sum(ew); s_top <- rank(-abs(e$Structure_Product)) <= sum(ew)
  data.frame(dataset = nm, pairs = nrow(e),
             spearman_abs = round(cor(abs(e$Weight_Product), abs(e$Structure_Product), method = "spearman"), 3),
             sign_agreement = mean(sign(e$Weight_Product) == sign(e$Structure_Product)),
             range_structure = sprintf("%.2f to %.2f", min(e$Structure_Product), max(e$Structure_Product)),
             same_top_n = sum(r_top & s_top), top_n = sum(ew))
}))
print(D, row.names = FALSE)
write.csv(D, "results/06_D_weight_vs_structure.csv", row.names = FALSE)

## ---------------- (E) IBD: network-level edge recurrence in the validation cohort ----------------
cat("\n(E) IBD: does the network recur when refitted on the independent validation cohort?\n")
f <- fits$IBD; E <- read.csv("results/04_IBD_edges.csv", stringsAsFactors = FALSE)
names(E)[names(E) == "Genus"] <- "Gene"
rec <- edge_recurrence(f, E, ibd$Xv, ibd$Yv, comp = 1, threshold = TAU)
cat(sprintf("  validation refit: matched component %d (|weight correlation| %.2f); selected genera shared %d/%d, metabolites %d/%d\n",
            rec$component, rec$weight_cor, rec$shared_X, sel(f)[["X"]], rec$shared_Y, sel(f)[["Y"]]))
cat(sprintf("  validation network: %d edges; discovery edges recurring (same sign, |w| >= %.2f): %d of %d\n",
            nrow(rec$new_edges), TAU, rec$n_recur, rec$n_ref))
E$Recurs_validation_refit <- rec$recurs
print(tapply(E$Recurs_validation_refit, E$Stability, function(z) sprintf("%d/%d", sum(z), length(z))))
## permutation null for recurrence: refit on validation data with Y rows permuted
set.seed(71); NP <- 200
null_rec <- vapply(seq_len(NP), function(i) {
  Yp <- ibd$Yv[sample.int(nrow(ibd$Yv)), , drop = FALSE]; rownames(Yp) <- rownames(ibd$Yv)
  edge_recurrence(f, E, ibd$Xv, Yp, 1, TAU)$n_recur
}, numeric(1))
cat(sprintf("  null (validation Y rows permuted, %d refits): median %.0f, 95th pct %.0f, max %.0f; p = %.3f\n",
            NP, median(null_rec), quantile(null_rec, .95), max(null_rec), (1 + sum(null_rec >= rec$n_recur)) / (NP + 1)))
## Reviewer 3's baseline: top-|r| pairs among all PRISM genus-metabolite pairs
pw <- pairwise_fdr(f$data$X, f$data$Y); N <- nrow(E)
top <- pw[order(-abs(pw$r)), ][seq_len(N), ]
rv <- mapply(function(a, b) cor(ibd$Xv[, a], ibd$Yv[, b]), top$Gene, top$Metabolite)
pv <- mapply(function(a, b) cor.test(ibd$Xv[, a], ibd$Yv[, b])$p.value, top$Gene, top$Metabolite)
top_rep <- sign(rv) == sign(top$r) & p.adjust(pv, "BH") < 0.05
cat(sprintf("  baseline: top %d |r| PRISM pairs, pairwise replication in validation (same sign, BH FDR < 0.05): %d of %d; shared with the network: %d\n",
            N, sum(top_rep), N, sum(paste(top$Gene, top$Metabolite) %in% paste(E$Gene, E$Metabolite))))
cat(sprintf("  network edges, pairwise replication (from 04): %d of %d\n", sum(E$Replicated), N))
top$r_validation <- rv; top$Replicated <- top_rep
write.csv(top, "results/06_E_IBD_top_r_pairs.csv", row.names = FALSE)
write.csv(data.frame(null_recurrence = null_rec), "results/06_E_IBD_recurrence_null.csv", row.names = FALSE)
names(E)[names(E) == "Gene"] <- "Genus"
write.csv(E, "results/06_E_IBD_edges_with_recurrence.csv", row.names = FALSE)
## structure measure at its permutation threshold
ts <- perm$IBD$threshold[["structure"]]
Es <- scca_to_network(f, 1, ts, measure = "structure")
rs <- edge_recurrence(f, Es, ibd$Xv, ibd$Yv, 1, ts, measure = "structure")
cat(sprintf("  structure-correlation network at its permutation threshold (%.3f): %d edges; recurring in validation refit: %d\n",
            ts, nrow(Es), rs$n_recur))

## ---------------- (F) component-1 scores by group ----------------
cat("\n(F) Component-1 scores by group\n")
sc <- rbind(
  data.frame(dataset = "nutrimouse", sample = rownames(fits$nutrimouse$data$X), group = nutrimouse$genotype, group2 = nutrimouse$diet,
             t_X = fits$nutrimouse$variates$X[, 1], t_Y = fits$nutrimouse$variates$Y[, 1]),
  data.frame(dataset = "MC903", sample = rownames(fits$MC903$data$X), group = mc$group, group2 = NA,
             t_X = fits$MC903$variates$X[, 1], t_Y = fits$MC903$variates$Y[, 1]),
  { s <- read.csv("results/04_IBD_comp1_scores.csv", stringsAsFactors = FALSE)
    data.frame(dataset = paste0("IBD_", s$Cohort), sample = s$Sample, group = s$Group, group2 = NA, t_X = s$X_score, t_Y = s$Y_score) })
for (ds in unique(sc$dataset)) {
  s <- sc[sc$dataset == ds, ]
  kw <- function(v, g) signif(kruskal.test(v ~ factor(g))$p.value, 2)
  cat(sprintf("  %-15s n = %3d; r(t_X, t_Y) = %.2f; group %s; Kruskal-Wallis p: t_X %s, t_Y %s",
              ds, nrow(s), cor(s$t_X, s$t_Y), paste(names(table(s$group)), table(s$group), collapse = "/"),
              kw(s$t_X, s$group), kw(s$t_Y, s$group)))
  if (ds == "nutrimouse") cat(sprintf("; diet p: t_X %s, t_Y %s", kw(s$t_X, s$group2), kw(s$t_Y, s$group2)))
  cat("\n")
}
write.csv(sc, "results/06_F_component1_scores.csv", row.names = FALSE)
sink()
