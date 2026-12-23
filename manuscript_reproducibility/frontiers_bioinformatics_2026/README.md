# OmicNetR — Frontiers in Bioinformatics (Technology and Code) reproducibility archive

Reproduces all results, tables and figures of:

> Chaudhary PP, Kaur M, Yadav M, Myles IA. OmicNetR: an R package for weight-derived
> bipartite networks from sparse canonical integration of two omics layers.

## Requirements
R >= 4.5, **OmicNetR 0.2.0** (GitHub release v0.2.0; CRAN currently serves 0.1.1, which
lacks the functions used here), mixOmics 6.34.0 (Bioconductor), igraph, ggplot2. Exact
versions used are in `results/sessionInfo.txt`.

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("mixOmics")
install.packages("remotes")
remotes::install_github("ppchaudhary/OmicNetR@v0.2.0")   # version described in the article
packageVersion("OmicNetR")                               # must be 0.2.0
```

`run_all.sh` stops with an error unless OmicNetR 0.2.0 is installed.

## Run
```bash
bash run_all.sh        # about 8 minutes on two CPU cores
```

| Script | Output | Manuscript |
|---|---|---|
| `00_verify_omic_scca.R` | `results/00_verify_omic_scca.txt` | Section 3.1, Table S1 |
| `01_nutrimouse.R` | `results/01_nutrimouse_*` | Sections 3.3–3.4, Table 2, Figure 2, Data Sheet 1 |
| `02_MC903_input_qc.R` | `results/02_MC903_input_qc.txt` | Section 2.6, Table S2 |
| `03_MC903_omicnetr.R` | `results/03_MC903_*` | Section 3.5, Table 2, Figure 4, Data Sheet 3 |
| `04_IBD_omicnetr.R` | `results/04_IBD_*` | Sections 3.2 and 3.4, Table 2, Table S3, Figure 3, Data Sheet 2 |
| `06_reviewer_checks.R` | `results/06_*` | Sections 2.3, 3.2 and 3.6, Figure 5, Tables S4–S5, Figure S1, Data Sheets 2 and 4 |
| `05_figures.R` | `figures/Figure1-5.(pdf,tif)`, `figures/FigureS1.*` | Figures 1–5, Figure S1 |
| `04a_IBD_prepare_inputs.R` | `data/IBD_*.csv` (already included) | Section 2.7 |

`helpers.R` contains the pairwise-correlation helpers and the script versions of the
permutation and stability procedures used by scripts 01, 03 and 04 (they give the same
results as the exported functions). Script 06 uses the exported OmicNetR 0.2.0 checks
(`scca_permutation_test()`, `edge_stability()`, `edge_recurrence()`, `project_scores()`,
`match_component()`).

**IBD preprocessing uses the discovery cohort (PRISM) only**: the pre-filter in 04a, the
final genus and metabolite filters, and the minimum used for half-minimum imputation are all
computed on PRISM samples and applied unchanged to the validation cohort.

## Data
* nutrimouse: distributed with mixOmics (`data(nutrimouse)`).
* IBD (Franzosa et al. 2019, Nat Microbiol): derived from the Curated Gut Microbiome-Metabolome
  Data Resource (Muller et al. 2022; MIT licence), dataset FRANZOSA_IBD_2019, commit 89a519d;
  see `data/README.md`.
* MC903: `data/RNA_seq_normalised.csv` (DESeq2 median-of-ratios normalised counts) and
  `data/Metabolomics_raw.csv` (un-normalised LC-MS peak areas); see `data/README.md`.

## Seeds
Fixed seeds are set inside the scripts (nutrimouse: 2, 11; MC903: 21, and exhaustive
leave-two-out subsampling; IBD: 31, 41; revision checks: 51, 61, 71). A few resampled fits print a mixOmics
"did not converge" warning; these fits are retained.
