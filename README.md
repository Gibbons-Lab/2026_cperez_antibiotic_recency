# Context-dependent associations between recent antibiotic treatment, gut microbiome composition, blood metabolites, and metabolic health

Code for the manuscript:

> Perez C, Alver SK, Pflieger L, Quinn-Bohmann N, Rappaport N, Magis AT, Burk RD, Qi Q, Kaplan R, Gibbons SM. *Context-dependent associations between recent antibiotic treatment, gut microbiome composition, blood metabolites, and metabolic health.* medRxiv (2026). https://doi.org/10.64898/2026.11.19.26368536

### Contact: 
Crystal Perez <br>
crystal.perez@isbscience.org

## Project Structure and Organization

The repository is organized into numbered subdirectories that follow the order of the Results section. All analyses were performed on a Linux-based high-performance computing environment (x86_64 architecture) with 40 CPU cores and 1 TB of RAM.

## Directory Overview
The following are located in the parent directory:

> #### 1. `reharmonized_abx_use_covariates.ipynb`
>This harmonizes antibiotic-recency questionnaire responses and covariates (age, sex, BMI, medication use, eGFR, genetic ancestry PCs) and applies the exclusion criteria (missing covariates; biosample collected within 30 days of the questionnaire).

>#### 2. `regression_functions.py`
>Reusable regression and plotting functions imported by the notebooks.

#### `01_diversity`
Alpha diversity (observed features, Berger-Parker dominance, Shannon), rarefaction, beta diversity (Bray-Curtis/Jaccard PCoA, PERMANOVA, PERMDISP, pairwise tests, enterotype assignment (Dirichlet multinomial mixture) and enrichment, predicted SCFA production and CAZyme family counts, and longitudinal linear mixed-effects models of alpha diversity in participants with a second stool sample.

#### `02_microbes`
Genus-level analyses of antibiotic recency: CLR-transformed relative abundance (linear regression) and presence/absence (logistic regression), and the circular heatmap figure.

#### `03_metabolites`
Regressions of antibiotic recency on blood metabolites (969 Arivale metabolites), selection of the 34 antibiotic-responsive metabolites, validation in HCHS/SOL and MetaCardis, and comparison with published glucose-intolerance metabolite associations.

#### `04_interactions_mets_diet`
Moderation analyses: (i) diet × antibiotic recency on alpha diversity; (ii) microbe presence/absence × binarized antibiotic use on each antibiotic-responsive metabolite.

#### `05_chemistries_health`
Regressions of 94 clinical chemistries on antibiotic recency, moderation by history of T2D, metabolomics-inferred BMI (metBMI) prediction error × antibiotic recency, and metabolite × antibiotic recency moderation of clinical chemistries (with leverage and robust-regression checks).

### Upstream processing not included in this repository
The following were run outside this repository; their outputs are read in as input files:
- 16S processing (mbtools/DADA2, RDP classifier with SILVA v132) of Arivale stool samples.
- Microbial community-scale metabolic modeling (MICOM) of SCFA production.
- PICRUSt2 CAZyme family predictions and Cayman CAZyme profiling of HCHS/SOL shotgun data.
- Metabolon metabolomics and Olink proteomics processing.

## Data Availability and Analysis Steps
>Qualified researchers can access the full Arivale deidentified dataset supporting the findings in this study for research purposes through signing a Data Use Agreement (DUA). Inquiries to access the data can be made at data-access{at}isbscience.org and will be responded to within 7 business days. The raw 16S amplicon sequencing data for Arivale are available in the Sequencing Read Archive under BioProjects: PRJNA826530 and PRJNA826648.

>The data and computer code used for the HCHS/SOL analyses can be obtained through the cohort study’s coordinating center at University of North Carolina-Chapel Hill. HCHS/SOL permits data sharing for HCHS/SOL–approved manuscript proposals with outside investigators. All data sharing is conducted in accordance with HCHS/SOL study and NIH policies and governed by a Data and Materials Distribution Agreement (DMDA) between UNC and the external institution, ensuring the confidentiality and privacy of HCHS/SOL participants and their families. Alternatively, de-identified HCHS/SOL data are publicly available at BioLINCC and dbGaP for the subset of the study cohort who authorized general use of their data at the time of informed consent.

To reproduce the results in this directory, please follow these steps:<br>
- Assemble the cohort: [notebook](https://github.com/Gibbons-Lab/2026_cperez_antibiotic_recency/blob/main/reharmonized_abx_use_covariates.ipynb)
- For analyses requiring microbiome data:
     - Get count table (e.g., perform id and days_in_program matching to get stool sample within 30 days): [script](https://github.com/Gibbons-Lab/2026_cperezantibiotic_recency/blob/main/02_microbes/abx_recency_get_genera.py)
     - Rarefy count table (used for diversity and presence/absence analyses): [notebook](https://github.com/Gibbons-Lab/2026_cperez_antibiotic_recency/blob/main/01_diversity/abx_recency_alpha_diversity.Rmd)
     - CLR regressions: [notebook](https://github.com/Gibbons-Lab/2026_cperez_antibiotic_recency/blob/main/02_microbes/abx_recency_microbe_CLR_regression.ipynb)
     - Presence/absence logistic regressions: [notebook](https://github.com/Gibbons-Lab/2026_cperez_antibiotic_recency/blob/main/02_microbes/abx_recency_microbe_logit_reg.ipynb)
     - Longitudinal alpha-diversity analyses: [get second sample](https://github.com/Gibbons-Lab/2026_cperez_antibiotic_recency/blob/main/01_diversity/stool_repeat_clients_for_lmm.ipynb), [rarefy](https://github.com/Gibbons-Lab/2026_cperez_antibiotic_recency/blob/main/01_diversity/abx_recency_alpha_diversity.Rmd), [linear-mixed model](https://github.com/Gibbons-Lab/2026_cperez_antibiotic_recency/blob/main/01_diversity/stool_repeat_client_lmm.Rmd)
     - Enterotypes: [assignment](https://github.com/Gibbons-Lab/2026_cperez_antibiotic_recency/blob/main/01_diversity/reharmonized_abx_recency_enterotypes.R) and [analysis](https://github.com/Gibbons-Lab/2026_cperez_antibiotic_recency/blob/main/01_diversity/test_enterotype_enrichment.Rmd)
- Metabolomics:
   - Arivale regression: [notebook](https://github.com/Gibbons-Lab/2026_cperez_antibiotic_recency/blob/main/03_metabolites/abx_recency_metabolites_reg.ipynb)
   - Validation with MetaCardis and HCHS/SOL data: [notebook](https://github.com/Gibbons-Lab/2026_cperez_antibiotic_recency/blob/main/03_metabolites/metacardis_SOL_validation.ipynb). MetaCardis data can be found [here](https://www.nature.com/articles/s41586-021-04177-9) and [here](https://www.nature.com/articles/s41591-022-01688-4).
   - Compilation of published literature: [notebook](https://github.com/Gibbons-Lab/2026_cperez_antibiotic_recency/blob/main/03_metabolites/metabolite_T2D_literature_comparison.ipynb). External datasets:
     -  Yousri et al. 2022 | DOI: 10.2337/db21-0490
     -  Wu et al. 2025 | DOI: 10.1038/s41591-025-03642-6
     -  Li et al. 2026 | DOI: 10.1038/s41591-025-04105-8
- Interactions/moderation analyses:
     - Diet (uses alpha diversity metrics calculated above): [notebook](https://github.com/Gibbons-Lab/2026_cperez_antibiotic_recency/blob/main/04_interactions_mets_diet/abx_diet_abx_interaction_alpha_diversity.ipynb)
     - Microbial genera presence/absence (uses metabolite hits found above): [notebook](https://github.com/Gibbons-Lab/2026_cperez_antibiotic_recency/blob/main/04_interactions_mets_diet/microbe_presence_interaction_regressions.ipynb)
- Chemistries
     - Initial regressions and History T2D moderation: [notebook](https://github.com/Gibbons-Lab/2026_cperez_antibiotic_recency/blob/main/05_chemistries_health/abx_clinical_chemistry_regressions.ipynb)
     - MetBMI analysis: obtain [coefficients](https://www.nature.com/articles/s41591-023-02248-0) from Watanabe et al., apply [coefficients](https://github.com/Gibbons-Lab/2026_cperez_antibiotic_recency/blob/main/05_chemistries_health/bBMI_Antibiotics_reharmonized.ipynb) and [imputation](https://github.com/Gibbons-Lab/2026_cperez_antibiotic_recency/blob/main/05_chemistries_health/missForest_imputation.R)

## Installation Guide

All dependencies (Python and R) are installed from a single [conda](https://docs.conda.io/en/latest/miniconda.html) environment file.

```bash
git clone https://github.com/Gibbons-Lab/2026_cperez_antibiotic_recency.git
cd 2026_cperez_antibiotic_recency
conda env create -f environment.yml
```

This creates an environment that can be used to run all analyses (typical install time ~ 3 minutes). The internal ISB package
`arivale_data_interface` is not included; it is only needed for notebooks that load Arivale participant-level data (see Data Availability).

## Demo
The demo creates the genus-level circular heatmap (Figure 2) from the summary-level tables in ciros_demo/. These summary-level tables are also provided in Table S2 and S3 in the paper's supplement. However, for this demo, nothing needs to be downloaded separately.

```bash
conda activate abx_env
cd 02_microbes
Rscript -e 'rmarkdown::render("microbe_sectioned_circos.Rmd")'
```

**Expected Output**
- ciros_demo/circos_sectioned_OR_CLR.pdf: circular heatmap of CLR-abundance coefficients and presence/absence odds ratios (Figure 2).
-  This should run in < 1 minute.

