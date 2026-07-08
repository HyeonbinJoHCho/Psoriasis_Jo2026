library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(cowplot)
library(Rmagic)
library(reticulate)


spatial.basedir <- "data/spatial/Castillo_SciImm2023/GITHUB-DATA"

normal.rdspath <- paste0(spatial.basedir, "/ST-DATA/HEALTHY-DATA/RDS-Files/HEALTHY_SKIN_SAMPLES_ST.RDS")
psoriasis.rdspath <- paste0(spatial.basedir, "/ST-DATA/PSORIASIS-DATA/RDS-Files/All_Samples_list.RDS")

normal.ST <- readRDS(normal.rdspath)
pso.ST <- readRDS(psoriasis.rdspath)

DefaultAssay(normal.ST) <- "Spatial"
normal.ST <- NormalizeData(normal.ST)

for (idx in 1:length(pso.ST)) {
    DefaultAssay(pso.ST[[idx]]) <- "Spatial"
}


normal_MAGIC_all <- magic(t(normal.ST@assays$Spatial@data), genes=c("all_genes"))

normal_MAGIC_all_t <- t(normal_MAGIC_all$result)
rownames(normal_MAGIC_all_t) <- colnames(normal_MAGIC_all$result)
colnames(normal_MAGIC_all_t) <- rownames(normal_MAGIC_all$result)

MAGIC_to_seuratObj_normal <- CreateAssayObject(data=normal_MAGIC_all_t)


normal.ST.copy <- normal.ST

normal.ST.tmp.images <- list()
for (tmpName in names(normal.ST.copy@images)) {
  normal.ST.tmp.images[[tmpName]] <- normal.ST.copy@images[[tmpName]]
}
normal.ST.copy@images <- normal.ST.tmp.images
validObject(normal.ST.copy)

normal.ST <- normal.ST.copy
normal.ST[["MAGIC"]] <- MAGIC_to_seuratObj_normal


for (idx in 1:length(pso.ST)) {
    pso_MAGIC_all <- magic(t(pso.ST[[idx]]@assays$Spatial@data), genes=c("all_genes"))

    pso_MAGIC_all_t <- t(pso_MAGIC_all$result)
    rownames(pso_MAGIC_all_t) <- colnames(pso_MAGIC_all$result)
    colnames(pso_MAGIC_all_t) <- rownames(pso_MAGIC_all$result)

    MAGIC_to_seuratObj_pso <- CreateAssayObject(data=pso_MAGIC_all_t)

    pso.ST[[idx]][["MAGIC"]] <- MAGIC_to_seuratObj_pso
}

saveRDS(normal.ST, "data/Castillo_SciImm2023_normal_MAGIC_ps_processed.rds")
saveRDS(pso.ST, "data/Castillo_SciImm2023_lesion_ps_processed.rds")






idx <- 9
tmp.pt.size.factor <- 300

sample_obj <- pso.ST[[idx]]
sample_obj$cDC2A_spot <- sample_obj@assays$Spatial@data["DSC2",]*sample_obj@assays$Spatial@data["LAMP3",]
sample_obj$Basal_spot <- sample_obj@assays$Spatial@data["DSG3",]*sample_obj@assays$Spatial@data["KRT5",]

img_raw <- SpatialPlot(sample_obj, image.alpha = 1, pt.size.factor = 0) +
  theme_void() +
  theme(legend.position = "none")

p1 <- SpatialFeaturePlot(sample_obj, features = "cDC2A_spot",
                        slot = "data", image.alpha = 0.0, pt.size.factor = tmp.pt.size.factor) + theme(legend.position = "right")

p2 <- SpatialFeaturePlot(sample_obj, features = "Basal_spot",
                        slot = "data", image.alpha = 0.0, pt.size.factor = tmp.pt.size.factor) + theme(legend.position = "right")

pdf(sprintf("figures/Pso_slide_idx%s_cDC2A_basal_spatial.pdf", idx), width=17, height=5)
(img_raw + p1 + p2)
dev.off()






result_list <- list()
for (sample_id in samples) {
  sample_obj <- pso.ST[[sample_id]]
  sample_obj$cDC2A_spot <- sample_obj@assays$Spatial@data["DSC2",]*sample_obj@assays$Spatial@data["LAMP3",]
  sample_obj$Basal_spot <- sample_obj@assays$Spatial@data["DSG3",]*sample_obj@assays$Spatial@data["KRT5",]

  tmp_conn_mat <- make_conn_mat_HB(sample_obj)
  score <- calc_bsc_HB_metadata("cDC2A_spot", "Basal_spot", sample_obj, tmp_conn_mat)$L_XY

  result_list[[sample_id]] <- data.frame(sample_id=sample_id, PASI=sample_obj$PASI[1], orig.ident=sample_obj$orig.ident[1], score=score)
}

result_df <- do.call(rbind, result_list)

result_df$isna <- ifelse(is.na(result_df$score), TRUE, FALSE)
result_df$score <- ifelse(is.na(result_df$score), 0, result_df$score)
result_df$isNL <- ifelse(grepl("Non-Lesional", result_df$orig.ident), TRUE, FALSE)

result_df_rmNL <- result_df %>% filter(isNL == FALSE)

pdf("figures/Lees_L_regression_cDC2A.pdf", width=8, height=4.5)
ggplot(result_df_rmNL, aes(x=PASI, y=score, shape=isna, size=isna)) +
  geom_point(stroke=2, color="black") +
  scale_shape_manual(values=c(16, 21)) +
  scale_size_manual(values=c(4, 3.)) +
  labs(shape="Absence of cDC2A spot", size="Absence of cDC2A spot") +
  geom_smooth(data=result_df_rmNL, aes(x=PASI, y=score), color="darkblue", fill="darkblue", alpha=.2, method="lm", linetype="dashed", inherit.aes = F) +
  geom_smooth(data=result_df_rmNL %>% filter(!isna), aes(x=PASI, y=score), color="darkorange", fill="darkorange", alpha=.2, method="lm", inherit.aes = F) +
  xlab("PASI") + ylab("Lee's L index") + cowplot::theme_cowplot() + background_grid()
dev.off()

summary(lm(formula = PASI ~ score, data=result_df_rmNL %>% filter(!isna)))
summary(lm(formula = PASI ~ score, data=result_df_rmNL))
