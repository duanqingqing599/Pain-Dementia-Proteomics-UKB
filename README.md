# Pain Phenotypes, Plasma Proteomics, and Incident Dementia

## Overview

This repository contains a reconstruction of the statistical
analysis workflow described in the manuscript:

“Association of Pain Phenotypes With Incident Dementia and
the Mediating Role of Plasma Proteomics:
A Prospective Cohort Study”

The study examines associations of pain location, duration,
overall pain status, chronic pain extent, and a weighted
composite pain score with incident all-cause dementia
in the UK Biobank.

Exploratory plasma proteomic analyses were conducted to
identify candidate proteins associated with the composite
pain score and incident dementia and to estimate
protein-specific indirect effects.

## Data availability

The study used UK Biobank data under Application 194434.

Individual-level UK Biobank data are not included in this
repository.

Researchers must obtain appropriate approval from UK Biobank
before accessing the required data.

https://www.ukbiobank.ac.uk/

## Analysis workflow

1. Cohort definition and exclusion criteria.
2. Pain phenotype classification.
3. Covariate definition.
4. Dementia ascertainment and follow-up.
5. Baseline characteristics.
6. Progressively adjusted Cox regression.
7. Multicollinearity assessment.
8. Proportional hazards diagnostics.
9. Stratified and extended Cox regression.
10. Piecewise Cox regression.
11. Fine–Gray competing risk regression.
12. Two- and five-year landmark analyses.
13. Subgroup and interaction analyses.
14. Mutually adjusted Cox regression.
15. Weighted composite pain score construction.
16. Restricted cubic spline analyses.
17. Proteomic quality control and standardization.
18. Proteome-wide association analyses.
19. LASSO and elastic net regression.
20. Survival mediation analysis.
21. GO and KEGG enrichment analyses.
22. STRING protein–protein interaction analysis.
23. Internal consistency checks.

## Software

Analyses are implemented in R.

Required packages include:

- survival
- cmprsk
- splines
- glmnet
- regmedint
- clusterProfiler
- org.Hs.eg.db
- AnnotationDbi
- httr

## Input data

The scripts require authorized, locally prepared
participant-level data.

The cohort input is a data frame with one row per
participant.

The proteomic input is a numeric NPX matrix with participant
identifiers as row names and protein identifiers as column
names.

The protein annotation file must contain the original
protein identifier, gene symbol, Entrez Gene ID, and
reviewed STRING identifier, where applicable.

## Reproducibility

The analysis configuration must be verified against the
original study specifications before numerical replication.

The scripts preserve unrounded regression coefficients
for score construction and perform multiple-testing
correction before significance filtering.

No participant-level data or fitted model objects should
be committed to this repository.

## Execution

Configure the local input directory and study-specific
parameters in 00_config.R.

Run:

source("run_all.R")

Record the R version and package versions using
sessionInfo() after execution.
