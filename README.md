# Spectral Perturbation-Based Feature Selection in TCGA-LUSC

This repository contains the code, processed datasets and computational workflows developed for a thesis project focused on spectral perturbation-based feature selection in transcriptomic data, using Lung Squamous Cell Carcinoma (LUSC) as a biological case study.

## Project Objective

The project investigates the influence of individual molecular features on the spectral properties of patient similarity graphs constructed from learned low-dimensional representations.

The proposed framework combines deep learning, graph theory and spectral perturbation analysis to prioritize molecular features and investigate their potential biological relevance.

Two molecular modalities are analyzed independently:

- Gene expression (mRNA)
- Precursor microRNA (miRNA) expression

The resulting candidates are subsequently integrated through annotated mature miRNA-gene interactions.

## Dataset

Data are derived from The Cancer Genome Atlas (TCGA), specifically the Lung Squamous Cell Carcinoma (TCGA-LUSC) cohort.

The spectral feature prioritization framework is applied to a common cohort of 106 tumor samples.

| Molecular modality | Patients | Input features | Latent dimensions |
|---|---:|---:|---:|
| Gene expression | 106 | 1,225 | 16 |
| Precursor miRNA expression | 106 | 352 | 16 |

Additional TCGA-LUSC expression data are used for downstream tumor-normal comparisons.

## Methodology

The computational workflow consists of the following steps:

1. Data preprocessing and quality assessment
2. Principal Component Analysis (PCA) as a linear baseline
3. Autoencoder-based dimensionality reduction
4. Patient similarity graph construction
5. Individual molecular feature perturbation
6. Graph Laplacian spectral analysis and feature ranking
7. Functional enrichment and biological characterization
8. Cross-omics miRNA-gene integration
9. Tumor-normal expression analysis

## Main Results

The spectral prioritization framework identified:

- 43 robust gene candidates, including 10 high-confidence genes
- 7 robust precursor miRNA candidates, including 5 high-confidence precursors
- 6 prioritized genes involved in 9 candidate regulatory relationships with 2 mature miRNAs

The selected molecular features were further investigated through functional annotations, biological databases and tumor-normal expression comparisons.

## Biological Resources

The downstream biological analyses utilize the following resources:

- EnrichR
- Human Protein Atlas (HPA)
- UALCAN
- miRBase
- TarBase
- miRTarBase
- TargetScan


## Scope and Limitations

The proposed framework is intended for exploratory molecular feature prioritization and hypothesis generation. Spectral perturbation scores quantify the sensitivity of learned patient similarity graph spectra to computational feature neutralization and should not be interpreted as direct evidence of biological causality or clinical biomarker validity.
