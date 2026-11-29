## 04a_IBD_prepare_inputs.R -- builds the IBD input matrices from the Curated Gut
## Microbiome-Metabolome Data Resource (Muller et al., 2022; MIT licence), dataset
## FRANZOSA_IBD_2019 (Franzosa et al., 2019), pinned to commit
## 89a519d8c832008fbc6e650453e83e2f04858d02 of
## https://github.com/borenstein-lab/microbiome-metabolome-curated-data
## Usage: Rscript 04a_IBD_prepare_inputs.R <path to data/processed_data/FRANZOSA_IBD_2019>
## Output (already included in the archive, so this step is optional):
##   data/IBD_genera_relab.csv, data/IBD_metabolites_named.csv, data/IBD_metadata.csv
args <- commandArgs(trailingOnly = TRUE)
src <- if (length(args)) args[1] else "FRANZOSA_IBD_2019"
rd <- function(f) read.delim(file.path(src, f), check.names = FALSE, stringsAsFactors = FALSE)
meta <- rd("metadata.tsv"); gen <- rd("genera.tsv"); mtb <- rd("mtb.tsv")
stopifnot(identical(meta$Sample, gen$Sample), identical(meta$Sample, mtb$Sample))
G <- as.matrix(gen[, -1]); rownames(G) <- gen$Sample
M <- as.matrix(mtb[, -1]); rownames(M) <- mtb$Sample
## keep genera present in >= 25% of samples with mean relative abundance >= 1e-5 (limits file size);
## the final filter is applied in 04_IBD_omicnetr.R
G <- G[, colMeans(G > 0) >= 0.25 & colMeans(G) >= 1e-5, drop = FALSE]
colnames(G) <- sub("^.*;g__", "", colnames(G))
colnames(G) <- make.unique(ifelse(colnames(G) == "", "unclassified", colnames(G)))
## keep metabolite clusters with a putative compound name (the rest are labelled ': NA')
M <- M[, !grepl(": NA$", colnames(M)), drop = FALSE]
dir.create("data", showWarnings = FALSE)
write.csv(data.frame(Sample = rownames(G), G, check.names = FALSE), "data/IBD_genera_relab.csv", row.names = FALSE)
write.csv(data.frame(Sample = rownames(M), M, check.names = FALSE), "data/IBD_metabolites_named.csv", row.names = FALSE)
meta$Cohort <- sub("\\..*$", "", meta$Sample)
write.csv(meta[, c("Sample", "Cohort", "Study.Group", "Age", "Fecal.Calprotectin", "antibiotic", "immunosuppressant", "mesalamine", "steroids")],
          "data/IBD_metadata.csv", row.names = FALSE)
cat(sprintf("Wrote %d samples, %d genera, %d named metabolite features\n", nrow(G), ncol(G), ncol(M)))
