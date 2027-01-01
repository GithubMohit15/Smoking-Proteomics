# Smoking proteomics

Analysis scripts for "Plasma Proteomic Signatures of Cigarette Smoking Identify Candidate Mediators of Smoking-related Diseases".

## Scripts

- `Association_analysis.R`: Protein associations with smoking traits using linear regression and HC3 robust standard errors. Reads `association_input.csv`, with participant-level covariates and batch-adjusted protein columns beginning with `OID`.
- `Two_sample_MR.R`: Instrument selection, LD clumping, harmonization, two-sample MR, and sensitivity analyses. Reads `exposure_GWAS.csv` and `outcome_GWAS.csv`.
- `MVMR.R`: Protein-disease associations conditional on lifetime smoking index (LSI), with conditional F-statistics calculated assuming zero covariance. Reads `protein_GWAS.csv`, `LSI_GWAS.csv`, and `disease_GWAS.csv`.
- `Colocalization.R`: Bayesian colocalization using `coloc.abf`. Reads matched regional summary statistics from `coloc_data.csv`.
- `Colocalization_SuSiE.R`: SuSiE fine-mapping and colocalization using a local LD reference panel. Reads matched regional summary statistics from `AAA_coloc_data.csv`.
- `Functional_enrichment.R`: Tissue-specific and disease ontology enrichment, separately for positive and negative associations. Reads `protein_associations_annotated.csv`.

## Use

Install the R packages listed in each script. Update input filenames, column names, analysis settings, and local LD reference paths before running. For association analyses, select the appropriate smoking groups and exposure transformation.

## Data

Participant-level data are not included because access is restricted. Obtain UKB and FHS data through their respective access procedures and GWAS summary statistics from the sources cited in the manuscript. Input filenames are placeholders for locally prepared data. Analysis details are provided in the manuscript and Supplementary Information.

