# OmicNetR — Frontiers in Bioinformatics (Technology and Code) reproducibility archive

Reproduces all results, tables and figures of:

> Chaudhary PP, Kaur M, Yadav M, Myles IA. OmicNetR: an R package for loading-derived
> bipartite networks from sparse canonical integration of two omics layers.

## Requirements
R >= 4.5, OmicNetR 0.1.2 (CRAN or GitHub release v0.1.2), mixOmics 6.34.0 (Bioconductor),
igraph, ggplot2. Exact versions used are in `results/sessionInfo.txt`.

```r
install.packages("OmicNetR")                    # >= 0.1.2
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("mixOmics")
```

## Run
```bash
bash run_all.sh        # about 3-5 minutes on a laptop
```

| Script | Output | Manuscript |
|---|---|---|
| `00_verify_omic_scca.R` | `results/00_verify_omic_scca.txt` | Section 3.1, Table S1 |
| `01_nutrimouse.R` | `results/01_nutrimouse_*` | Sections 3.3–3.4, Table 2, Figure 2, Data Sheet 1 |
| `02_MC903_input_qc.R` | `results/02_MC903_input_qc.txt` | Section 2.6, Table S2 |
| `03_MC903_omicnetr.R` | `results/03_MC903_*` | Section 3.5, Table 2, Figure 4, Data Sheet 3 |
| `04_IBD_omicnetr.R` | `results/04_IBD_*` | Sections 3.2 and 3.4, Table 2, Table S3, Figure 3, Data Sheet 2 |
| `05_figures.R` | `figures/Figure1-4.(pdf,tif)` | Figures 1–4 |
| `04a_IBD_prepare_inputs.R` | `data/IBD_*.csv` (already included) | Section 2.6 |

`helpers.R` contains the permutation, subsampling-stability and pairwise-correlation
functions. Model fitting and edge construction use only exported OmicNetR functions
(`align_omics()`, `omic_scca()`, `scca_to_network()`, `plot_bipartite_network()`).

## Data
* nutrimouse: distributed with mixOmics (`data(nutrimouse)`).
* IBD (Franzosa et al. 2019, Nat Microbiol): derived from the Curated Gut Microbiome-Metabolome
  Data Resource (Muller et al. 2022; MIT licence), dataset FRANZOSA_IBD_2019, commit 89a519d;
  see `data/README.md`.
* MC903: `data/RNA_seq_normalised.csv` (DESeq2 median-of-ratios normalised counts) and
  `data/Metabolomics_raw.csv` (un-normalised LC-MS peak areas); see `data/README.md`.

## Seeds
Fixed seeds are set inside the scripts (nutrimouse: 2, 11; MC903: 21, and exhaustive
leave-two-out subsampling; IBD: 31, 41). A few resampled fits print a mixOmics
"did not converge" warning; these fits are retained.
