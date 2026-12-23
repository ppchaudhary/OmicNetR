# Input data

## MC903 (ear skin; 5 oleic acid OA1–OA5, 5 diluent DIL1–DIL5)
Rows are features, columns are samples; the first column (`SampleID`) holds feature names.

| File | Content | Normalised? |
|---|---|---|
| `RNA_seq_normalised.csv` | 35,682 genes; DESeq2 median-of-ratios normalised counts (non-integer). Size factors recomputed on this file are 1.00–1.06. | Yes (library size). Not log-transformed. |
| `Metabolomics_raw.csv` | 17,058 LC-MS features; raw peak areas, 0 = not detected. 15,788 features are unannotated and named by mass. | **No.** PQN is applied in `scripts/02_MC903_input_qc.R`. |

Feature names were made unique with `make.unique()` (28 duplicated gene symbols,
212 duplicated metabolite names). Raw RNA-seq reads: NCBI BioProject PRJNA918729.

## IBD (Franzosa et al. 2019, Nat Microbiol 4:293–305)
Derived by `scripts/04a_IBD_prepare_inputs.R` from the Curated Gut Microbiome-Metabolome Data
Resource (Muller et al. 2022, npj Biofilms Microbiomes 8:79; MIT licence;
https://github.com/borenstein-lab/microbiome-metabolome-curated-data, commit
89a519d8c832008fbc6e650453e83e2f04858d02, folder data/processed_data/FRANZOSA_IBD_2019).
Samples are rows.

| File | Content |
|---|---|
| `IBD_genera_relab.csv` | 220 samples x 830 GTDB genera (relative abundance; pre-filter computed on PRISM samples only: present in >= 10% of PRISM samples with PRISM mean >= 1e-5, a superset of the final filter in 04_IBD_omicnetr.R) |
| `IBD_metabolites_named.csv` | 220 samples x 466 metabolite features with a putative compound name (total-signal normalised intensities) |
| `IBD_metadata.csv` | Cohort (PRISM = discovery, Validation), diagnosis (CD, UC, Control), age, faecal calprotectin, medications |
