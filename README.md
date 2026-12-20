# Immune-State Organization of Cofactor Acquisition and Utilization in Autism and Other Diseases

## Overview

This project presents a cross-disease transcriptomic framework for studying cofactor-associated gene expression in relation to immune polarization. It integrates 19 vitamin and mineral systems with CD4⁺ lineage-associated programs, cellular energy metabolism, inflammation, and chromatin regulation.

The associated manuscript examines shared immune-state organization across health and disease and identifies disease-associated differences in autism spectrum disorder (ASD).

## Analytical framework

Cofactor-associated genes are organized into four functional layers:

| Layer | Biological function |
| --- | --- |
| CAS | Cellular Acquisition Systems |
| CPS | Cofactor Processing and Activation Systems |
| CUS | Cofactor Utilization Systems |
| CRS | Cofactor Recycling, Storage, Export, and Clearance Systems |

The Cofactor Utilization–Supply Gap (CUSG) is calculated as:

```
CUSG = (CAS + CPS) / 2 - CUS
```

The Adaptive Immune Polarization Architecture (AIPA-H) is a fixed transcriptional contrast between two CD4⁺ lineage-associated program groups:

```
AIPA-H = mean(zTH1, zTfh, zFOXP3-Treg, zTr1-like)
         - mean(zTH2, zTH17)
```

These scores describe transcriptional relationships. They do not directly measure immune-cell abundance, intracellular cofactor concentrations, enzyme activity, or metabolic flux.

## Data sources

The analyses use publicly available transcriptomic datasets from the NCBI Gene Expression Omnibus (GEO).

| Dataset | Condition | Role |
| --- | --- | --- |
| [GSE18123](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE18123) | ASD (GPL570 and GPL6244) | Discovery |
| [GSE185263](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE185263) | Sepsis | Comparator |
| [GSE3365](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE3365) | Crohn's disease | Comparator |
| [GSE141631](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE141631) | Allergy | Comparator |
| [GSE65391](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE65391) | Pediatric systemic lupus erythematosus | Comparator |
| [GSE140829](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE140829) | Cognitive impairment/dementia | Comparator |
| [GSE42133](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE42133) | ASD | External validation |
| [GSE6575](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE6575) | ASD | External validation |

## Analysis workflow

1. Cohort-specific transcriptomic preprocessing and gene annotation.
2. Calculation of CD4⁺ lineage-associated programs and AIPA-H.
3. Scoring of the four cofactor layers and calculation of CUSG.
4. Comparison of immune-state and disease-associated transcriptional contrasts.
5. Cross-cohort reproducibility and permutation analyses.
6. Cross-validated reconstruction of cofactor acquisition scores from cellular-state programs.
7. Exploratory analysis of cofactor–chromatin coupling, including SLC52A2.

## Reproducibility

The main statistical analyses were performed in R 4.5.3. The curated cofactor gene dictionary contains 301 unique genes and 328 gene assignments across 19 cofactor systems.

The manuscript and supplementary materials describe the cohort selection, scoring definitions, statistical methods, and sensitivity analyses. Each cohort is processed independently to avoid cross-platform normalization.

## Interpretation and limitations

The framework is intended for research and hypothesis generation, not clinical diagnosis or treatment. Direct biochemical measurements and experimental validation are required to establish the physiological significance of transcriptomic associations.

## Citation

Dervishi, A. *Immune-state organization of cofactor acquisition and utilization in autism and other diseases: a cross-disease transcriptomic analysis.* Associated manuscript.

Related publication: [Metabolites (2026), 16(6), 416](https://doi.org/10.3390/metabo16060416).

## Author

**Albion Dervishi, MD**

- ORCID: [0000-0001-7140-836X](https://orcid.org/0000-0001-7140-836X)
- Website: [albionanalytics.com](https://albionanalytics.com)
