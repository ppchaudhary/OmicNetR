## 01_nutrimouse.R -- OmicNetR on the nutrimouse data distributed with mixOmics.
## gene: 120 pre-selected hepatic genes, normalised log-scale expression (40 mice)
## lipid: 21 hepatic fatty acids, percentage of total fatty acids (rows sum to 100)
source("scripts/helpers.R")
dir.create("results", showWarnings = FALSE)
data(nutrimouse, package = "mixOmics")
X <- as.matrix(nutrimouse$gene); Y <- as.matrix(nutrimouse$lipid)
rownames(X) <- rownames(Y) <- paste0("M", seq_len(nrow(X)))
al <- suppressMessages(align_omics(X, Y)); X <- al$X; Y <- al$Y

PX <- 0.75; PY <- 0.50; TAU <- 0.05; NCOMP <- 2
B <- 500; P <- 1000

sink("results/01_nutrimouse_summary.txt", split = TRUE)
cat("Input checks\n")
cat(sprintf("  samples = %d; genes = %d; lipids = %d\n", nrow(X), ncol(X), ncol(Y)))
cat(sprintf("  gene value range = %.2f to %.2f (log scale); per-sample median range = %.2f to %.2f\n",
            min(X), max(X), min(apply(X, 1, median)), max(apply(X, 1, median))))
cat(sprintf("  lipid row sums: %.2f to %.2f (compositional percentages)\n", min(rowSums(Y)), max(rowSums(Y))))

fit <- fit_quiet(X, Y, NCOMP, PX, PY)
saveRDS(fit, "results/01_nutrimouse_fit.rds")
lc <- latent_cor(fit)
cat(sprintf("\nModel: omic_scca(n_components = %d, penalty_X = %.2f, penalty_Y = %.2f)\n", NCOMP, PX, PY))
cat(sprintf("  selected on comp 1: %d genes, %d lipids\n", sum(fit$loadings$X[,1] != 0), sum(fit$loadings$Y[,1] != 0)))
cat(sprintf("  latent-variable correlation: comp1 = %.3f, comp2 = %.3f\n", lc[1], lc[2]))

## Permutation null
null_cc <- perm_latent_cor(X, Y, PX, PY, P = P)
p_perm <- (1 + sum(null_cc >= abs(lc[1]))) / (P + 1)
cat(sprintf("\nPermutation test (%d permutations of Y rows): null comp1 correlation median = %.3f, 95th pct = %.3f, max = %.3f; observed = %.3f; p = %.4f\n",
            P, median(null_cc), quantile(null_cc, 0.95), max(null_cc), abs(lc[1]), p_perm))
write.csv(data.frame(null_comp1_cor = null_cc), "results/01_nutrimouse_permutation_null.csv", row.names = FALSE)

## Network
edges <- scca_to_network(fit, comp_select = 1, weight_threshold = TAU)
cat(sprintf("\nscca_to_network(comp_select = 1, weight_threshold = %.2f): %d edges (%d genes x %d lipids possible = %d)\n",
            TAU, nrow(edges), sum(fit$loadings$X[,1] != 0), sum(fit$loadings$Y[,1] != 0),
            sum(fit$loadings$X[,1] != 0) * sum(fit$loadings$Y[,1] != 0)))
cat(sprintf("  positive = %d, negative = %d\n", sum(edges$Weight_Product > 0), sum(edges$Weight_Product < 0)))

## Stability
st <- edge_stability(X, Y, fit, edges, PX, PY, TAU, B = B, frac = 0.8, ncomp = NCOMP, seed = 11)
E <- st$edges
cat(sprintf("\nSubsampling stability (%d x 80%% subsamples):\n", B)); print(table(E$Stability))
cat(sprintf("  reference component 1 re-emerged as component 2 in %.1f%% of subsamples; median |loading correlation| with reference = %.2f\n",
            100 * mean(st$matched_comp != 1), median(st$match_cor)))

## Pairwise correlation comparison (Reviewer 1, point 6)
pw <- pairwise_fdr(X, Y)
E <- merge(E, pw, by = c("Gene", "Metabolite"), all.x = TRUE, sort = FALSE)
E$Sign_Agrees_With_r <- sign(E$Weight_Product) == sign(E$r)
E <- E[order(-abs(E$Weight_Product)), ]
write.csv(E, "results/01_nutrimouse_edges.csv", row.names = FALSE)
write.csv(data.frame(Feature = names(st$feat_x), Freq = st$feat_x), "results/01_nutrimouse_gene_selection_freq.csv", row.names = FALSE)
write.csv(data.frame(Feature = names(st$feat_y), Freq = st$feat_y), "results/01_nutrimouse_lipid_selection_freq.csv", row.names = FALSE)

sig <- pw[pw$FDR < 0.05, ]
in_net <- edge_key(sig) %in% edge_key(E)
cat(sprintf("\nPairwise Pearson + BH: %d of %d gene-lipid pairs at FDR < 0.05\n", nrow(sig), nrow(pw)))
cat(sprintf("  network edges also FDR < 0.05 pairwise: %d of %d\n", sum(E$FDR < 0.05), nrow(E)))
cat(sprintf("  network edges with |r| < 0.3: %d\n", sum(abs(E$r) < 0.3)))
cat(sprintf("  sign of loading product agrees with sign of pairwise r: %d of %d\n", sum(E$Sign_Agrees_With_r), nrow(E)))
cat(sprintf("  FDR-significant pairs NOT in the network: %d (involving %d genes and %d lipids)\n",
            sum(!in_net), length(unique(sig$Gene[!in_net])), length(unique(sig$Metabolite[!in_net]))))
cat(sprintf("  Spearman correlation between |loading product| and |r| over network edges: %.2f\n",
            cor(abs(E$Weight_Product), abs(E$r), method = "spearman")))
## What a single component summarises: how much of the cross-correlation among the selected
## features is reproduced by the rank-1 loading structure?
sel_g <- names(which(fit$loadings$X[,1] != 0)); sel_l <- names(which(fit$loadings$Y[,1] != 0))
R <- cor(X[, sel_g], Y[, sel_l]); U <- outer(fit$loadings$X[sel_g,1], fit$loadings$Y[sel_l,1])
cat(sprintf("  correlation between pairwise r and loading product over all %d selected-feature pairs: %.2f\n",
            length(R), cor(as.vector(R), as.vector(U))))
cat("\nGroup association of comp-1 scores (for orientation only):\n")
print(round(tapply(fit$variates$X[,1], nutrimouse$genotype, mean), 2))
print(round(tapply(fit$variates$X[,1], nutrimouse$diet, mean), 2))
print(round(tapply(fit$variates$X[,2], nutrimouse$diet, mean), 2))
cat("\nTop 15 edges:\n"); print(head(E[, c("Gene","Metabolite","Weight_Product","Selection_Frequency","r","FDR")], 15), row.names = FALSE)
sink()
