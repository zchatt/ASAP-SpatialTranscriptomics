# Subset GeoMx Seurat object to the ROIs used in Fig. 1F-H
# (revision_fig1fh_sex_shape.R): CTR donors, TH segment, SNV / SND / VTA ROIs.
suppressPackageStartupMessages({library(Seurat); library(dplyr)})

geomx_data <- "/Users/zacc/USyd/spatial_transcriptomics/analysis/geomx/geomx_oct2023/analysis/geomx_oct2023_seurat.Rdata"
out_dir    <- "/Users/zacc/USyd/ASAP/manuscripts/Nicolau_2025/revision/zenodo"
load(geomx_data)

md <- gxdat_s@meta.data
keep <- rownames(md)[which(md$ROI %in% c("SNV", "SND", "VTA") & md$segment == "TH" & md$Diagnosis == "CTR")]

# rebuild a clean object: raw counts + normalized data + metadata only
# (dimensional reductions / scale.data were computed on all 902 ROIs, so dropped)
counts <- LayerData(gxdat_s, assay = "RNA", layer = "counts")[, keep]
norm   <- LayerData(gxdat_s, assay = "RNA", layer = "data")[, keep]
# layer rownames carry underscores; object features use dashes (Seurat convention)
stopifnot(identical(gsub("_", "-", rownames(counts)), rownames(gxdat_s)),
          identical(gsub("_", "-", rownames(norm)),   rownames(gxdat_s)))
rownames(counts) <- rownames(norm) <- rownames(gxdat_s)

# metadata: keep exactly the columns of the previous CRN/Zenodo GeoMx upload
# (geomx_vila_unmask.rds), with donor IDs replaced by the same de-identified "Case N" recode
ref_rds <- "/Users/zacc/USyd/ASAP/CRN_upload/CRN_upload_v3.0/vila_geomx_unmasked/artifacts/geomx_vila_unmask.rds"
ref_md  <- readRDS(ref_rds)@meta.data
shared  <- intersect(rownames(md), rownames(ref_md))
recode  <- unique(data.frame(Brainbank_ID = md[shared, "Brainbank_ID"],
                             Brainbank_ID_recode = ref_md[shared, "Brainbank_ID_recode"]))
stopifnot(!anyDuplicated(recode$Brainbank_ID), !anyDuplicated(recode$Brainbank_ID_recode))

md <- md[keep, ]
md$Brainbank_ID_recode <- recode$Brainbank_ID_recode[match(md$Brainbank_ID, recode$Brainbank_ID)]
stopifnot(!anyNA(md$Brainbank_ID_recode))
md <- md[, colnames(ref_md)]

gx <- CreateSeuratObject(counts = counts, project = "Nicolau2025_GeoMx")
gx <- SetAssayData(gx, assay = "RNA", layer = "data", new.data = norm)
stopifnot(identical(rownames(gx@meta.data), rownames(md)))
gx@meta.data <- md  # direct assignment (AddMetaData broken by Seurat/SeuratObject version mismatch)
stopifnot(identical(as.matrix(LayerData(gx, layer = "data")), as.matrix(norm)),
          identical(colnames(gx@meta.data), colnames(ref_md)),
          identical(sapply(gx@meta.data, class), sapply(ref_md, class)))

cat("Object:\n"); print(gx)
cat("\nMetadata (str):\n"); str(gx@meta.data)
cat("\nExample rows:\n"); print(head(gx@meta.data, 3))
cat("\nROIs:\n"); print(table(gx@meta.data$ROI))
d <- unique(gx@meta.data[, c("Brainbank_ID_recode", "Sex", "Age", "PMD hs", "Diagnosis")])
cat("\nDonors:", nrow(d), "\n"); print(d[order(as.numeric(sub("Case ", "", d$Brainbank_ID_recode))), ], row.names = FALSE)
cat("\nROIs per donor x ROI:\n"); print(table(gx@meta.data$Brainbank_ID_recode, gx@meta.data$ROI))

cat("\nTH / SNCA present:", all(c("TH","SNCA") %in% rownames(gx)), "\n")
saveRDS(gx, file.path(out_dir, "geomx_nicolau2025_CTR_TH_SN_VTA.rds"))
cat("\nSaved.\n")
