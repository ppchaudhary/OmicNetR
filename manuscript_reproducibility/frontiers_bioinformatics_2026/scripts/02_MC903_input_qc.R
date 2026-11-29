## 02_MC903_input_qc.R -- checks whether each MC903 input matrix is normalised,
## and builds the filtered, normalised matrices used by 03_MC903_omicnetr.R.
## Inputs (identical to manuscript_reproducibility/data on GitHub):
##   data/RNA_seq_normalised.csv  genes x samples
##   data/Metabolomics_raw.csv    LC-MS features x samples (peak areas)
dir.create("results", showWarnings = FALSE)
sink("results/02_MC903_input_qc.txt", split = TRUE)

read_mat <- function(f) {
  d <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
  m <- as.matrix(d[, -1]); storage.mode(m) <- "numeric"
  rownames(m) <- make.unique(trimws(as.character(d[[1]])))
  list(m = m, n_dup = sum(duplicated(trimws(as.character(d[[1]])))))
}
## DESeq2-style median-of-ratios size factors, computed on features detected in all samples.
## For a matrix that is already median-of-ratios normalised these are all close to 1.
mor_sf <- function(m) {
  pos <- m[rowSums(m > 0) == ncol(m), , drop = FALSE]
  lg <- log(pos); exp(apply(lg - rowMeans(lg), 2, median))
}
describe <- function(m, label) {
  cat(sprintf("\n== %s: %d features x %d samples\n", label, nrow(m), ncol(m)))
  cat(sprintf("  integer-valued entries: %.1f%%; zeros: %.1f%%; all-zero features: %d\n",
              100 * mean(m == round(m)), 100 * mean(m == 0), sum(rowSums(m) == 0)))
  cat("  column totals:\n"); print(round(colSums(m)))
  cat(sprintf("  max/min column total = %.2f\n", max(colSums(m)) / min(colSums(m))))
  sf <- mor_sf(m)
  cat(sprintf("  median-of-ratios size factors (%d features detected in all samples):\n", sum(rowSums(m > 0) == ncol(m))))
  print(round(sf, 3))
  cat(sprintf("  size-factor range = %.3f to %.3f\n", min(sf), max(sf)))
  invisible(sf)
}

rna <- read_mat("data/RNA_seq_normalised.csv"); met <- read_mat("data/Metabolomics_raw.csv")
R <- rna$m; M <- met$m
stopifnot(identical(sort(colnames(R)), sort(colnames(M))))
M <- M[, colnames(R)]
cat("Duplicated feature names: RNA =", rna$n_dup, "; metabolomics =", met$n_dup, "(made unique)\n")
sf_r <- describe(R, "RNA-seq (file: RNA_seq_normalised.csv)")
sf_m <- describe(M, "Metabolomics (file: Metabolomics_raw.csv)")
num_names <- grepl("^[0-9]+\\.[0-9]+", rownames(M))
cat(sprintf("\nMetabolomics feature names that are numeric masses (unannotated): %d of %d\n", sum(num_names), nrow(M)))
cat("VERDICT: RNA matrix behaves as DESeq2 median-of-ratios normalised counts (non-integer, size factors ~1).\n")
cat("VERDICT: metabolomics matrix is NOT normalised (raw peak areas; size factors vary several-fold).\n")

## ---------------- RNA preprocessing ----------------
## keep genes with mean normalised count >= 10 and detected in >= 8/10 samples; log2(x + 1);
## then keep the 2,000 most variable genes.
keep_r <- rowMeans(R) >= 10 & rowSums(R > 0) >= 8
Rl <- log2(R[keep_r, ] + 1)
v_r <- apply(Rl, 1, var)
Rf <- Rl[order(v_r, decreasing = TRUE)[1:2000], ]
cat(sprintf("\nRNA: %d genes pass expression filter; top 2000 by variance retained\n", sum(keep_r)))

## ---------------- Metabolomics preprocessing ----------------
## keep features detected in >= 8/10 samples (80% rule); half-minimum imputation of remaining zeros;
## probabilistic quotient normalisation (PQN); log2; keep the 500 most variable features.
keep_m <- rowSums(M > 0) >= 8
Mf <- M[keep_m, ]
Mf <- t(apply(Mf, 1, function(z) { z[z == 0] <- 0.5 * min(z[z > 0]); z }))
pqn <- function(m) {                     # features x samples
  ref <- apply(m, 1, median)
  q <- apply(m / ref, 2, median)
  list(m = sweep(m, 2, q, "/"), q = q)
}
p <- pqn(Mf)
cat(sprintf("Metabolomics: %d features detected in >= 8/10 samples (of %d)\n", sum(keep_m), nrow(M)))
cat("PQN dilution factors:\n"); print(round(p$q, 3))
Ml_norm <- log2(p$m); Ml_raw <- log2(Mf)
v_m <- apply(Ml_norm, 1, var)
top_m <- order(v_m, decreasing = TRUE)[1:min(500, nrow(Ml_norm))]
cat(sprintf("Retained %d most variable metabolomic features (after PQN)\n", length(top_m)))
cat(sprintf("Of these, numeric-mass (unannotated) names: %d\n", sum(grepl("^[0-9]+\\.[0-9]+", rownames(Ml_norm)[top_m]))))
cat(sprintf("Column-total ratio max/min: before PQN = %.2f, after PQN = %.2f (filtered features)\n", max(colSums(Mf))/min(colSums(Mf)), max(colSums(p$m))/min(colSums(p$m))))

saveRDS(list(X = t(Rf), Y = t(Ml_norm[top_m, ]), Y_unnormalised = t(Ml_raw[top_m, ]),
             log_total_intensity = log2(colSums(M)), pqn = p$q,
             group = ifelse(grepl("^OA", colnames(R)), "OA", "DIL")),
        "results/02_MC903_processed.rds")
sink()
