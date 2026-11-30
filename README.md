# Context-dependent associations between recent antibiotic treatment, gut microbiome composition, blood metabolites, and metabolic health

Code for the manuscript:

> Perez C, Alver SK, Pflieger L, Quinn-Bohmann N, Rappaport N, Magis AT, Burk RD, Qi Q, Kaplan R, Gibbons SM. *Context-dependent associations between recent antibiotic treatment, gut microbiome composition, blood metabolites, and metabolic health.* medRxiv (2026). https://doi.org/10.64898/2026.11.19.26368536

## Project Structure and Organization

The repository is organized into numbered subdirectories that follow the order of the Results section.

## Directory Overview
The following are located in the parent directory:

> #### 1. `reharmonized_abx_use_covariates.ipynb`
>This harmonizes antibiotic-recency questionnaire responses and covariates (age, sex, BMI, medication use, eGFR, genetic ancestry PCs) and >applies the exclusion criteria (missing covariates; biosample collected within 30 days of the questionnaire).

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

### Contact: 
Crystal Perez <br>
crystal.perez@isbscience.org
