# ============================================================================
# Nicolau et al. (2025) — GeoMx spatial transcriptomics analysis (Fig. 1F-H)
#
# Reproduces the human GeoMx analyses from the deposited Seurat object
#   geomx_nicolau2025_CTR_TH_SN_VTA.rds
# (Nanostring GeoMx Human Whole Transcriptome Atlas; TH+ segments from
#  ventral substantia nigra (SNV), dorsal substantia nigra (SND) and ventral
#  tegmental area (VTA) of 10 control donors; 129 ROIs).
#
# Analyses
#   1. Differential expression, SNV vs VTA/SND (limma-voom), adjusted for
#      DV200, age, sex, post-mortem delay and GeoMx collection plate, with
#      donor modelled as a blocking factor (duplicateCorrelation).
#   2. Fig. 1F / 1G: TH and SNCA normalised expression by region
#      (donor-level means; points shaped by donor sex).
#   3. Fig. 1H: TH vs SNCA correlation by region (ROI level; OLS fit).
#
# Usage
#   Rscript nicolau2025_geomx_analysis.R [path/to/geomx_nicolau2025_CTR_TH_SN_VTA.rds] [out_dir]
#   Defaults: the .rds in the working directory; outputs to ./results
# ============================================================================

suppressPackageStartupMessages({
  library(Seurat)       # Seurat object handling
  library(edgeR)        # DGEList, TMM normalisation
  library(limma)        # voom, duplicateCorrelation, lmFit, eBayes
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(ggpmisc)      # stat_poly_line / stat_poly_eq
})

args    <- commandArgs(trailingOnly = TRUE)
rds     <- if (length(args) >= 1) args[1] else "geomx_nicolau2025_CTR_TH_SN_VTA.rds"
out_dir <- if (length(args) >= 2) args[2] else "results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

region_col <- c("SNV" = "red", "VTA/SND" = "grey")
sex_shape  <- c("F" = 21, "M" = 24)     # open circle vs open triangle

# ------------- load data ----------------
gx <- readRDS(rds)
exp_dat  <- as.matrix(LayerData(gx, assay = "RNA", layer = "counts"))  # raw counts -> voom
expr_mat <- as.matrix(LayerData(gx, assay = "RNA", layer = "data"))    # normalised -> plotting

meta_dat <- gx@meta.data
colnames(meta_dat) <- make.names(colnames(meta_dat))
meta_dat <- meta_dat %>%
  mutate(
    region       = factor(ifelse(ROI == "SNV", "SNV", "VTA/SND"), levels = c("VTA/SND", "SNV")),
    Sex          = factor(Sex),
    Age          = as.numeric(Age),
    DV200        = as.numeric(DV200),
    PMD.hs       = as.numeric(PMD.hs),
    Brainbank_ID = factor(Brainbank_ID_recode),
    # GeoMx collection plate, encoded in the sample ID (DSP-<plate>-<row>-<well>)
    Plate_ID     = factor(sub("^DSP-([0-9]+)-.*$", "\\1", SampleID))
  )
stopifnot(identical(rownames(meta_dat), colnames(exp_dat)))

cat("ROIs by region:\n");  print(table(meta_dat$ROI, meta_dat$region))
cat("\nDonors by sex:\n"); print(table(unique(meta_dat[, c("Brainbank_ID", "Sex")])$Sex))

# ---------------------------------------------------------------------------
# 1. limma-voom: SNV vs VTA/SND, blocked by donor
# ---------------------------------------------------------------------------
dge <- DGEList(exp_dat, group = meta_dat$region)
dge <- calcNormFactors(dge)

design <- model.matrix(~ region + DV200 + Age + Sex + PMD.hs + Plate_ID, data = meta_dat)
dup <- duplicateCorrelation(dge$counts, design = design, block = meta_dat$Brainbank_ID)
vm  <- voom(dge, design = design, plot = FALSE)
fit <- lmFit(vm, design = design, block = meta_dat$Brainbank_ID, correlation = dup$consensus)

cm   <- makeContrasts(regionSNV = regionSNV, levels = colnames(design))
fit2 <- eBayes(contrasts.fit(fit, contrasts = cm))
tt   <- topTable(fit2, coef = "regionSNV", number = Inf, adjust.method = "BH")
cat("\nWithin-donor consensus correlation:", round(dup$consensus, 4), "\n")
write.csv(tt, file.path(out_dir, "DEG_region_SNV_vs_VTA-SND_voom_blockDonor.csv"))

p_to_stars <- function(p) {
  if (is.na(p)) return("ns")
  if (p < 0.001) return("***")
  if (p < 0.01)  return("**")
  if (p < 0.05)  return("*")
  "ns"
}

gene_interest <- c("TH", "SNCA")
deg_subset <- tt[gene_interest, , drop = FALSE]
deg_subset$Gene  <- gene_interest
deg_subset$stars <- vapply(deg_subset$adj.P.Val, p_to_stars, character(1))
cat("\nGenes of interest (SNV vs VTA/SND):\n")
print(deg_subset[, c("Gene", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "stars")])
write.csv(deg_subset, file.path(out_dir, "DEG_TH_SNCA_region_SNV_vs_VTA-SND.csv"), row.names = FALSE)

donor_sex <- meta_dat %>% distinct(Brainbank_ID, Sex)

# ---------------------------------------------------------------------------
# 2. Fig. 1F / 1G — TH and SNCA by region (donor-level means, mean ± SD)
# ---------------------------------------------------------------------------
plot_gene_bar <- function(g, panel_label) {
  donor_region <- tibble(
    Brainbank_ID = meta_dat$Brainbank_ID,
    region       = meta_dat$region,
    expr         = as.numeric(expr_mat[g, ])
  ) %>%
    group_by(Brainbank_ID, region) %>%
    summarise(expr = mean(expr, na.rm = TRUE), .groups = "drop") %>%
    left_join(donor_sex, by = "Brainbank_ID")

  summary_stats <- donor_region %>%
    group_by(region) %>%
    summarise(mean = mean(expr), sd = sd(expr), n = n(), .groups = "drop")
  cat("\n", g, " donor-level summary:\n", sep = ""); print(summary_stats)

  y_pos <- max(summary_stats$mean + summary_stats$sd) * 1.5

  p <- ggplot(summary_stats, aes(x = region, y = mean, fill = region)) +
    geom_col(width = 0.65, color = NA) +
    geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd, color = region),
                  width = 0.18, linewidth = 0.7) +
    geom_jitter(data = donor_region,
                aes(x = region, y = expr, color = region, shape = Sex),
                fill = "white", stroke = 0.9, size = 2.6, width = 0.07, height = 0) +
    scale_fill_manual(values = region_col, guide = "none") +
    scale_color_manual(values = region_col, guide = "none") +
    scale_shape_manual(values = sex_shape, name = "Sex") +
    labs(title = paste0(panel_label, ". ", g), x = "Region", y = "Normalized Expression") +
    theme_classic(base_size = 12) +
    theme(
      axis.text   = element_text(size = 11, color = "black"),
      axis.text.x = element_text(angle = 35, vjust = 1, hjust = 1),
      plot.title  = element_text(face = "bold", hjust = 0.5, size = 12)
    ) +
    annotate("text", x = 1.5, y = y_pos, label = deg_subset[g, "stars"], size = 5)

  ggsave(file.path(out_dir, paste0("Fig1", panel_label, "_", g, "_region.pdf")), p, width = 4.2, height = 3.8)
  ggsave(file.path(out_dir, paste0("Fig1", panel_label, "_", g, "_region.png")), p, width = 4.2, height = 3.8, dpi = 600)
  p
}

plot_gene_bar("TH",   "F")
plot_gene_bar("SNCA", "G")

# ---------------------------------------------------------------------------
# 3. Fig. 1H — TH vs SNCA correlation by region (ROI level)
# ---------------------------------------------------------------------------
df <- tibble(
  Brainbank_ID = meta_dat$Brainbank_ID,
  region       = factor(meta_dat$region, levels = c("SNV", "VTA/SND")),
  SNCA         = as.numeric(expr_mat["SNCA", ]),
  TH           = as.numeric(expr_mat["TH", ])
) %>%
  left_join(donor_sex, by = "Brainbank_ID")

cat("\nTH-SNCA linear fits by region:\n")
for (r in levels(df$region)) {
  s <- summary(lm(SNCA ~ TH, data = df[df$region == r, ]))
  cat(sprintf("  %-8s n=%d  slope=%.4f  R2=%.3f  p=%.3g\n", r, sum(df$region == r),
              coef(s)["TH", 1], s$r.squared, coef(s)["TH", 4]))
}

p_h <- ggplot(df, aes(x = TH, y = SNCA, color = region, shape = Sex)) +
  geom_point(fill = "white", stroke = 0.9, size = 2.6, alpha = 0.9) +
  stat_poly_line(aes(shape = NULL), formula = y ~ x, se = FALSE, linewidth = 0.9) +
  stat_poly_eq(aes(shape = NULL), formula = y ~ x,
               use_label = c("eq", "R2", "p.value"),
               label.x.npc = "left", label.y.npc = c(0.95, 0.85),
               size = 4, parse = TRUE, show.legend = FALSE) +
  scale_color_manual(values = region_col, name = "Region") +
  scale_shape_manual(values = sex_shape, name = "Sex") +
  labs(title = "H. Correlation of TH and SNCA by Region", x = "TH expression", y = "SNCA expression") +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        axis.text  = element_text(size = 11, color = "black"),
        legend.position = "top")

ggsave(file.path(out_dir, "Fig1H_TH_SNCA_corr.pdf"), p_h, width = 6.2, height = 5.2)
ggsave(file.path(out_dir, "Fig1H_TH_SNCA_corr.png"), p_h, width = 6.2, height = 5.2, dpi = 600)

# ------------- software versions ----------------
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
cat("\nDone. Outputs written to:", normalizePath(out_dir), "\n")
