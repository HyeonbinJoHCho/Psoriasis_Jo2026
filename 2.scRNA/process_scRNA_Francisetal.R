library(data.table)
library(dplyr)
library(ggplot2)
library(RColorBrewer)
library(patchwork)
library(cowplot)
library(stringr)
library(Seurat)
library(SeuratDisk)
library(ggnewscale)
library(harmony)


GSE228421.dir <- "data/singlecell/GSE228421_NatComm_Pso_therapy"

samplenames <- grep(".features.tsv.gz", list.files(GSE228421.dir), value=T)
samplenames <- gsub(".features.tsv.gz", "", samplenames)

GSE228421_list <- list()
for (tmpSample in samplenames) {
  tmpSeuratObj <- ReadMtx(
    mtx=paste0(GSE228421.dir, "/", tmpSample, ".matrix.mtx.gz"),
    cells=paste0(GSE228421.dir, "/", tmpSample, ".barcodes.tsv.gz"),
    features=paste0(GSE228421.dir, "/", tmpSample, ".features.tsv.gz")
  )
  tmpSeuratObj <- CreateSeuratObject(counts=tmpSeuratObj, min.features = 200)
  tmp_samplename <- stringr::str_match(tmpSample, "GSM\\d+_(P\\w+)")[,2]
  tmpSeuratObj@meta.data$samplename <- tmp_samplename
  GSE228421_list[[tmp_samplename]] <- tmpSeuratObj
}


for (i in names(GSE228421_list)) {
  print(i)
  tmpSeurat <- GSE228421_list[[i]]
  tmpSeurat <- SeuratObject::UpdateSeuratObject(tmpSeurat)

  tmpSeurat <- tmpSeurat %>% subset(nCount_RNA >= 500 & nFeature_RNA >= 100)

  tmpSeurat[["percent.mt"]] <- PercentageFeatureSet(tmpSeurat, pattern = "^MT-")
  tmpSeurat <- tmpSeurat %>% subset(percent.mt < 10)

  MAD.threshold <- 3
  countMAD <- mad(tmpSeurat$nCount_RNA)
  countMedian <- median(tmpSeurat$nCount_RNA)
  tmpSeurat$nCount_MAD <- abs(tmpSeurat$nCount_RNA - countMedian) / countMAD
  tmpSeurat <- subset(tmpSeurat, nCount_MAD < MAD.threshold)

  GSE228421_list[[i]] <- tmpSeurat
}






GSE228421.merged <- merge(x=GSE228421_list[[1]], y=GSE228421_list[-1])
GSE228421.merged <- JoinLayers(GSE228421.merged)
GSE228421.merged <- UpdateSeuratObject(GSE228421.merged)

GSE228421.merged.SCT <- GSE228421.merged %>%
                                NormalizeData() %>%
                                SCTransform(vars.to.regress = c("percent.mt"))


DefaultAssay(GSE228421.merged.SCT) <- "SCT"

integ_features <- SelectIntegrationFeatures(object.list = SplitObject(GSE228421.merged.SCT, split.by="samplename"),
                                            nfeatures = 2000, assay=rep("SCT", 20))

VariableFeatures(GSE228421.merged.SCT) <- integ_features

GSE228421.merged.SCT <- RunPCA(GSE228421.merged.SCT,
                                                      assay = "SCT", npcs = 30)

GSE228421.merged.SCT <- RunHarmony(GSE228421.merged.SCT,
				group.by.vars = "samplename", dims.use=1:30,
				assay.use = "SCT", plot_convergence = TRUE, lambda=NULL)

GSE228421.merged.SCT <- RunUMAP(GSE228421.merged.SCT,
                                   reduction = "harmony", assay = "SCT", dims = 1:20)

GSE228421.merged.SCT <- FindNeighbors(object = GSE228421.merged.SCT,
                                                             dims=1:20, reduction = "harmony")
GSE228421.merged.SCT <- FindClusters(GSE228421.merged.SCT, resolution = 0.4)

GSE228421.merged.SCT$Patient <- unlist(lapply(GSE228421.merged.SCT$samplename, function(x) {strsplit(x, "_")[[1]][1]}))
GSE228421.merged.SCT$Visit <- unlist(lapply(GSE228421.merged.SCT$samplename, function(x) {strsplit(x, "_")[[1]][2]}))
GSE228421.merged.SCT$Tissue <- unlist(lapply(GSE228421.merged.SCT$samplename, function(x) {strsplit(x, "_")[[1]][3]}))

GSE228421.merged.SCT$Annotation <- case_when(GSE228421.merged.SCT$seurat_clusters %in% c(0, 10, 16, 22) ~ "Fibroblast",
                                             GSE228421.merged.SCT$seurat_clusters %in% c(1, 2, 5, 7, 20, 24, 4, 18, 23, 27, 14) ~ "Keratinocyte",
                                             GSE228421.merged.SCT$seurat_clusters %in% c(17) ~ "Melanocyte",
                                             GSE228421.merged.SCT$seurat_clusters %in% c(25) ~ "Eccrine gland",
                                             GSE228421.merged.SCT$seurat_clusters %in% c(9) ~ "Mast cell",
                                             GSE228421.merged.SCT$seurat_clusters %in% c(15) ~ "T cell",
                                             GSE228421.merged.SCT$seurat_clusters %in% c(3, 12, 28) ~ "Myeloid",
                                             GSE228421.merged.SCT$seurat_clusters %in% c(8, 11, 13, 21, 26) ~ "Endothelial",
                                             GSE228421.merged.SCT$seurat_clusters %in% c(6, 19) ~ "Smooth muscle"
                                             )

p_allmajor <- DimPlot(GSE228421.merged.SCT, group.by="Annotation", reduction="umap", cols=cell_type_colors_2,
               pt.size=.5, label=T, label.size=6, repel=T) + NoLegend() + NoAxes()

pdf("Manuscript/Main_fig/Fig5_F_1_umap.pdf", width=5, height=4)
p_allmajor
dev.off()


major.marker.list <- list(
  Keratinocyte=c("KRT14", "KRT1", "DMKN", "FLG"),
  Melanocyte=c("DCT", "TYRP1", "PMEL"),
  `Eccrine gland`=c("SCGB1D2", "PIP", "SCGB1B2P"),
  Endothelial=c("PECAM1", "CLDN5", "FABP4"),
  Fibroblast=c("DCN", "COL1A1", "CFD"),
  `Smooth muscle`=c("TAGLN", "ACTA2", "MYL9"),
  `Nerve cell`=c("MPZ", "PLP1", "S100B"),
  `T cell`=c("CD3D", "IL32", "CXCR4"),
  Myeloid=c("HLA-DRA", "CD74", "LYZ"),
  `Mast cell`=c("TPSAB1", "CPA3", "CTSG")
)
major.marker.list <- major.marker.list[c("Keratinocyte", "Fibroblast",
                                                                                "T cell", "Endothelial", "Smooth muscle",
                                                                                "Melanocyte", "Myeloid", "Eccrine gland",
                                                                                "Mast cell", "Nerve cell")]

p_markerdot <- DotPlot(GSE228421.merged.SCT,
        features=as.character(unlist(major.marker.list)),
        group.by="seurat_clusters",
        assay="RNA",
        ) +
  theme(axis.text.x = element_text(angle = 45, hjust=1., face = "italic"),
        axis.text.y= element_text(size=10),
        axis.title = element_blank())
p_markerdot

saveRDS(GSE228421.merged.SCT, "data/singlecell/GSE228421_NatComm_Pso_therapy/GSE228421_processed_250209.rds")






tmptmp.myeloid <- readRDS("data/singlecell/GSE173706_NatComm2023/GSE173706_prep3_Myeloid_SCT_returnUMAPmodel_250209.rds")
tmptmp.T<- readRDS("data/singlecell/GSE173706_NatComm2023/GSE173706_prep3_Tcell_SCT_returnUMAPmodel_250209.rds")
tmptmp.keratinocyte <- readRDS("data/singlecell/GSE173706_NatComm2023/GSE173706_prep3_Keratinocyte_SCT_returnUMAPmodel_250209.rds")






GSE228421.merged.All.KER <- GSE228421.merged.SCT %>% subset((Annotation == "Keratinocyte"))

DefaultAssay(GSE228421.merged.All.KER) <- "SCT"

GSE228421.merged.All.KER <- GSE228421.merged.All.KER %>%
                                NormalizeData() %>% ScaleData() %>% FindVariableFeatures()

tmptmp.keratinocyte[['harmony2']] <- CreateDimReducObject(embeddings = tmptmp.keratinocyte[['harmony_celltype']]@cell.embeddings,
                                           key = "harmony2_",
                                           loadings = tmptmp.keratinocyte[['pca_celltype']]@feature.loadings,
                                           assay = "SCT_celltype")

DefaultAssay(tmptmp.keratinocyte) <- "SCT_celltype"


SCTVariableFeatures_HB <- function(obj, modelnumber, n=2000) {
resid.var <- obj@assays$SCT_celltype@SCTModel.list[[modelnumber]]@feature.attributes$residual_variance
names(resid.var)<- rownames(obj@assays$SCT_celltype@SCTModel.list[[modelnumber]]@feature.attributes)
names(sort(resid.var, decr=TRUE)[1:n])
}
VariableFeatures(tmptmp.keratinocyte) <- SCTVariableFeatures_HB(tmptmp.keratinocyte, "model1.2")

tmp.model <- tmptmp.keratinocyte@assays$SCT_celltype@SCTModel.list$model1.2
tmptmp.keratinocyte@assays$SCT_celltype@SCTModel.list <- list()
tmptmp.keratinocyte@assays$SCT_celltype@SCTModel.list$model1 <- tmp.model

anchor  <- FindTransferAnchors(reference = tmptmp.keratinocyte,
                             reference.reduction = "harmony2",
                             normalization.method = "SCT",
                             query = GSE228421.merged.All.KER,
                             features = VariableFeatures(tmptmp.keratinocyte),
                             reference.assay="SCT_celltype", query.assay = "SCT",
                             k.filter = NA
)

GSE228421.merged.All.KER.mapquery <- MapQuery(anchorset = anchor,
                  query = GSE228421.merged.All.KER,
                  reference = tmptmp.keratinocyte,
                  refdata = list(celltype = "Celltype_subtype2"),
                  reference.reduction = "harmony2",
                  reduction.model = "umap_celltype"
)

table(GSE228421.merged.All.KER.mapquery$predicted.celltype)
DimPlot(GSE228421.merged.All.KER.mapquery, group.by="predicted.celltype", reduction="ref.umap")






GSE228421.merged.All.MYE <- GSE228421.merged.SCT %>% subset((Annotation == "Myeloid"))

DefaultAssay(GSE228421.merged.All.MYE) <- "SCT"

tmptmp.myeloid[['harmony2']] <- CreateDimReducObject(embeddings = tmptmp.myeloid[['harmony_celltype']]@cell.embeddings,
                                         key = "harmony2_",
                                         loadings = tmptmp.myeloid[['pca_celltype']]@feature.loadings,
                                         assay = "SCT_celltype")

DefaultAssay(tmptmp.myeloid) <- "SCT_celltype"


SCTVariableFeatures_HB <- function(obj, modelnumber, n=3000) {
resid.var <- obj@assays$SCT_celltype@SCTModel.list[[modelnumber]]@feature.attributes$residual_variance
names(resid.var)<- rownames(obj@assays$SCT_celltype@SCTModel.list[[modelnumber]]@feature.attributes)
names(sort(resid.var, decr=TRUE)[1:n])
}
VariableFeatures(tmptmp.myeloid) <- SCTVariableFeatures_HB(tmptmp.myeloid, "model1.6")

tmp.model <- tmptmp.myeloid@assays$SCT_celltype@SCTModel.list$model1.6
tmptmp.myeloid@assays$SCT_celltype@SCTModel.list <- list()
tmptmp.myeloid@assays$SCT_celltype@SCTModel.list$model1 <- tmp.model

anchor  <- FindTransferAnchors(reference = tmptmp.myeloid,
                             reference.reduction = "harmony2",
                             normalization.method = "SCT",
                             query = GSE228421.merged.All.MYE,
                             features = VariableFeatures(tmptmp.myeloid),
                             reference.assay="SCT_celltype", query.assay = "SCT",
                             k.filter = NA
)

GSE228421.merged.All.MYE.mapquery <- MapQuery(anchorset = anchor,
                  query = GSE228421.merged.All.MYE,
                  reference = tmptmp.myeloid,
                  refdata = list(celltype = "Celltype_subtype2"),
                  reduction.model = "umap_celltype")

GSE228421.merged.All.MYE.mapquery <- subset(GSE228421.merged.All.MYE.mapquery, predicted.celltype.score>0.50)
dim(GSE228421.merged.All.MYE.mapquery)
DimPlot(GSE228421.merged.All.MYE.mapquery, group.by="predicted.celltype", reduction="ref.umap")






GSE228421.merged.All.T <- GSE228421.merged.SCT %>% subset((Annotation == "T"))

DefaultAssay(GSE228421.merged.All.T) <- "SCT"

GSE228421.merged.All.T <- GSE228421.merged.All.T %>%
                                NormalizeData() %>% ScaleData() %>% FindVariableFeatures()

tmptmp.T[['harmony2']] <- CreateDimReducObject(embeddings = tmptmp.T[['harmony_celltype']]@cell.embeddings,
                                           key = "harmony2_",
                                           loadings = tmptmp.T[['pca_celltype']]@feature.loadings,
                                           assay = "SCT_celltype")

 DefaultAssay(tmptmp.T) <- "SCT_celltype"


 SCTVariableFeatures_HB <- function(obj, modelnumber, n=3000) {
  resid.var <- obj@assays$SCT_celltype@SCTModel.list[[modelnumber]]@feature.attributes$residual_variance
  names(resid.var)<- rownames(obj@assays$SCT_celltype@SCTModel.list[[modelnumber]]@feature.attributes)
  names(sort(resid.var, decr=TRUE)[1:n])
}
VariableFeatures(tmptmp.T) <- SCTVariableFeatures_HB(tmptmp.T, "model1.7")

tmp.model <- tmptmp.T@assays$SCT_celltype@SCTModel.list$model1.7
tmptmp.T@assays$SCT_celltype@SCTModel.list <- list()
tmptmp.T@assays$SCT_celltype@SCTModel.list$model1 <- tmp.model

 anchor  <- FindTransferAnchors(reference = tmptmp.T,
                               reference.reduction = "harmony2",
                               normalization.method = "SCT",
                               query = GSE228421.merged.All.T,
                               features = VariableFeatures(tmptmp.T),
                               reference.assay="SCT_celltype", query.assay = "SCT",
                               k.filter = NA
 )

 GSE228421.merged.All.T.mapquery <- MapQuery(anchorset = anchor,
                    query = GSE228421.merged.All.T,
                    reference = tmptmp.T,
                    refdata = list(celltype = "Celltype_subtype2"),
                    reference.reduction = "harmony2",
                    reduction.model = "umap_celltype"
 )

GSE228421.merged.All.T.mapquery <- subset(GSE228421.merged.All.T.mapquery, predicted.celltype.score>0.50)
DimPlot(GSE228421.merged.All.T.mapquery, group.by="predicted.celltype", reduction="ref.umap")






saveRDS(GSE228421.merged.All.T.mapquery, "data/singlecell/GSE228421_NatComm_Pso_therapy/GSE228421_MapQuery_Tcell_all_250209.rds")
saveRDS(GSE228421.merged.All.MYE.mapquery, "data/singlecell/GSE228421_NatComm_Pso_therapy/GSE228421_MapQuery_Myeloid_all_250209.rds")
saveRDS(GSE228421.merged.All.KER.mapquery, "data/singlecell/GSE228421_NatComm_Pso_therapy/GSE228421_MapQuery_Keratinocyte_all_250209_tmp.rds")
