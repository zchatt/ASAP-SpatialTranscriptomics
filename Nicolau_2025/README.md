# Spatial Transcriptomic Scripts used for Nicolau et al. 2025

1. [nicolau2025_geomx_analysis.R](nicolau2025_geomx_analysis.R)
    - Analysis of Nanostring GeoMx (Human Whole Transcriptome Atlas) TH+ ROIs reproducing Fig. 1F-H: limma-voom differential expression of SNV vs VTA/SND (adjusted for DV200, age, sex, post-mortem delay and GeoMx collection plate), TH and SNCA expression by region, and TH-SNCA correlation by region.
    - Usage: `Rscript nicolau2025_geomx_analysis.R geomx_nicolau2025_CTR_TH_SN_VTA.rds results`

2. [make_geomx_rds.R](make_geomx_rds.R)
    - Subsets the full GeoMx Seurat object to the ROIs used in Nicolau et al. (controls, TH segment, SNV/SND/VTA) and formats the metadata for deposition. Input paths are local; provided for transparency.

Low-level GeoMx data processing (QC, normalisation) is described [here](/geomx/lowlevel/README.md).

# Datasets

1. geomx_nicolau2025_CTR_TH_SN_VTA.rds (Zenodo: DOI 10.5281/zenodo.XXXXXXX)
    - Seurat object of GeoMx control dataset: 9,012 genes x 129 TH+ ROIs (SNV n=49, SND n=43, VTA n=37) from 10 control donors (7 F, 3 M). Layers `counts` (raw) and `data` (normalised).
    - Metadata: `ROI`, `scan name`, `segment`, `SampleID`, `PMD hs`, `Brainregion`, `DV200`, `Age`, `Sex`, `Diagnosis`, `Brainbank_ID_recode` (de-identified donor). GeoMx collection plate is encoded in `SampleID` (`DSP-<plate>-<row>-<well>`).

# Software

| Software | Version | URL | RRID |
|---|---|---|---|
| R | 4.5.1 | https://www.r-project.org | RRID:SCR_001905 |
| Bioconductor | 3.22 | https://bioconductor.org | RRID:SCR_006442 |
| limma | 3.65.4 | https://bioconductor.org/packages/limma | RRID:SCR_010943 |
| edgeR | 4.7.5 | https://bioconductor.org/packages/edgeR | RRID:SCR_012802 |
| Seurat | 5.4.0 | https://satijalab.org/seurat | RRID:SCR_016341 |
| SeuratObject | 5.3.0 | https://cran.r-project.org/package=SeuratObject | — |
| ggplot2 | 4.0.2 | https://ggplot2.tidyverse.org | RRID:SCR_014601 |
| ggpmisc | 0.6.2 | https://cran.r-project.org/package=ggpmisc | — |
| dplyr | 1.2.0 | https://dplyr.tidyverse.org | RRID:SCR_016708 |
| tibble | 3.3.1 | https://tibble.tidyverse.org | — |
