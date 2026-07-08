library(dplyr)
library(data.table)
library(Seurat)
library(SeuratDisk)
library(ggplot2)
library(patchwork)
library(cowplot)
library(ggnewscale)
library(stringr)
library(harmony)
library(DoubletFinder)

options(Seurat.object.assay.version = "v3")
options(future.globals.maxSize = 16000 * 1024^2)


GSE151177_GSE183047_data_dir <- "data/singlecell/GSE278330_JACI2025/GSE278330_Reused_GSE151177_GSE183047"

GSE151177_GSE183047_sample_files <- list.files(GSE151177_GSE183047_data_dir, pattern = "_matrix.mtx.gz", full.names = FALSE)
GSE151177_GSE183047_sample_prefixes <- gsub("_matrix.mtx.gz", "", GSE151177_GSE183047_sample_files)

GSE151177_GSE183047_seurat_list <- lapply(GSE151177_GSE183047_sample_prefixes, function(prefix) {
  mtx <- ReadMtx(
    mtx = file.path(GSE151177_GSE183047_data_dir, paste0(prefix, "_matrix.mtx.gz")),
    features = file.path(GSE151177_GSE183047_data_dir, paste0(prefix, "_features.tsv.gz")),
    cells = file.path(GSE151177_GSE183047_data_dir, paste0(prefix, "_barcodes.tsv.gz"))
  )
  obj <- CreateSeuratObject(counts = mtx,
                            min.cells=0,
                            min.features=0)
  obj$orig.ident <- prefix
  return(obj)
})
names(GSE151177_GSE183047_seurat_list) <- GSE151177_GSE183047_sample_prefixes


for (i in 1:length(GSE151177_GSE183047_seurat_list)) {
  print(i)
  GSE151177_GSE183047_seurat_list[[i]] <- GSE151177_GSE183047_seurat_list[[i]] %>% subset(nCount_RNA >= 500 & nFeature_RNA >= 100)

  GSE151177_GSE183047_seurat_list[[i]][["percent.mt"]] <- PercentageFeatureSet(GSE151177_GSE183047_seurat_list[[i]], pattern = "^MT-")
  GSE151177_GSE183047_seurat_list[[i]] <- GSE151177_GSE183047_seurat_list[[i]] %>% subset(percent.mt < 10)

  MAD.threshold <- 3
  countMAD <- mad(GSE151177_GSE183047_seurat_list[[i]]$nCount_RNA)
  countMedian <- median(GSE151177_GSE183047_seurat_list[[i]]$nCount_RNA)
  GSE151177_GSE183047_seurat_list[[i]]$nCount_MAD <- abs(GSE151177_GSE183047_seurat_list[[i]]$nCount_RNA - countMedian) / countMAD
  GSE151177_GSE183047_seurat_list[[i]] <- subset(GSE151177_GSE183047_seurat_list[[i]], nCount_MAD < MAD.threshold)

  GSE151177_GSE183047_seurat_list[[i]] <- CreateSeuratObject(counts = GSE151177_GSE183047_seurat_list[[i]]@assays$RNA@counts,
                                                    project=as.character(GSE151177_GSE183047_seurat_list[[i]]$orig.ident[1]),
                                                   meta.data=GSE151177_GSE183047_seurat_list[[i]]@meta.data)
}

saveRDS(GSE151177_GSE183047_seurat_list,
        "data/singlecell/GSE278330_JACI2025/processed/GSE151177_GSE183047_before_DoubletFinder_251026.RData")






for (i in 1:length(GSE151177_GSE183047_seurat_list)) {
  print(i)
  GSE151177_GSE183047_seurat_list[[i]] <- SCTransform(GSE151177_GSE183047_seurat_list[[i]])
  GSE151177_GSE183047_seurat_list[[i]] <- RunPCA(GSE151177_GSE183047_seurat_list[[i]])

  sweep.res.list_tmp <- paramSweep(GSE151177_GSE183047_seurat_list[[i]], PCs = 1:10, sct = TRUE, num.cores = 8)
  sweep.stats_tmp <- summarizeSweep(sweep.res.list_tmp, GT = FALSE)
  bcmvn_tmp <- find.pK(sweep.stats_tmp)

  BCmax.idx <- which.max(bcmvn_tmp$BCmetric)
  selected.pK <- as.numeric(as.character.factor(bcmvn_tmp[BCmax.idx,"pK"]))

  GSE151177_GSE183047_seurat_list[[i]] <- FindNeighbors(object = GSE151177_GSE183047_seurat_list[[i]], reduction = "pca")
  GSE151177_GSE183047_seurat_list[[i]] <- FindClusters(GSE151177_GSE183047_seurat_list[[i]], resolution=0.3)

  annotations <- GSE151177_GSE183047_seurat_list[[i]]$seurat_clusters
  homotypic.prop <- modelHomotypic(annotations)
  nExp_poi <- round(0.04*nrow(GSE151177_GSE183047_seurat_list[[i]]@meta.data))
  nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop))

  GSE151177_GSE183047_seurat_list[[i]] <- doubletFinder(GSE151177_GSE183047_seurat_list[[i]], PCs = 1:10, pN = 0.25, pK = selected.pK, nExp = nExp_poi, reuse.pANN = FALSE, sct = TRUE)

  tmp.pANN.column <- grep("pANN", colnames(GSE151177_GSE183047_seurat_list[[i]]@meta.data), value=T)

  GSE151177_GSE183047_seurat_list[[i]] <- doubletFinder(GSE151177_GSE183047_seurat_list[[i]], PCs = 1:10, pN = 0.25, pK = selected.pK, nExp = nExp_poi.adj, sct = TRUE)
}

saveRDS(GSE151177_GSE183047_seurat_list,
           "data/singlecell/GSE173706_NatComm2023/GSE151177_GSE183047_after_DoubletFinder_251026.RData")

GSE151177_GSE183047_seurat_list.filtered <- lapply(GSE151177_GSE183047_seurat_list,
                                         function(x) {
                                           tmp.colname <- colnames(x@meta.data)[ncol(x@meta.data)]
                                           x <- x[,x[[tmp.colname]]=="Singlet"]
                                           return(x)
                                         })






GSE151177_GSE183047.merged <- merge(x=GSE151177_GSE183047_seurat_list.filtered[[1]], y=GSE151177_GSE183047_seurat_list.filtered[-1])

GSE151177_GSE183047.merged.SCT <- GSE151177_GSE183047.merged %>%
                                NormalizeData() %>%
                                SCTransform()


DefaultAssay(GSE151177_GSE183047.merged.SCT) <- "SCT"

integ_features <- SelectIntegrationFeatures(object.list = SplitObject(GSE151177_GSE183047.merged.SCT, split.by="orig.ident"),
                                            nfeatures = 2000, assay=rep("SCT", length(GSE151177_GSE183047_seurat_list.filtered)))

VariableFeatures(GSE151177_GSE183047.merged.SCT) <- integ_features

GSE151177_GSE183047.merged.SCT <- RunPCA(GSE151177_GSE183047.merged.SCT,
                                                      assay = "SCT", npcs = 30)

GSE151177_GSE183047.merged.SCT <- RunHarmony(GSE151177_GSE183047.merged.SCT,
				group.by.vars = "orig.ident", dims.use=1:30,
				assay.use = "SCT", plot_convergence = TRUE, lambda=NULL)

GSE151177_GSE183047.merged.SCT <- RunUMAP(GSE151177_GSE183047.merged.SCT,
                                   reduction = "harmony", assay = "SCT", dims = 1:20)

GSE151177_GSE183047.merged.SCT <- FindNeighbors(object = GSE151177_GSE183047.merged.SCT,
                                                             dims=1:20, reduction = "harmony")
GSE151177_GSE183047.merged.SCT <- FindClusters(GSE151177_GSE183047.merged.SCT, resolution = 0.6)

GSE151177_GSE183047.merged.SCT$sample.id <- unlist(lapply(GSE151177_GSE183047.merged.SCT$orig.ident, function(x) {strsplit(x, "_")[[1]][1]}))
GSE151177_GSE183047.merged.SCT$indiv.id <- unlist(lapply(GSE151177_GSE183047.merged.SCT$orig.ident, function(x) {strsplit(x, "_")[[1]][2]}))
GSE151177_GSE183047.merged.SCT$Tissue <- ifelse(grepl("Psoriasis", as.character(GSE151177_GSE183047.merged.SCT$orig.ident)),
                                                "PP", "NS")

GSE151177_GSE183047.merged.SCT.filtered <- GSE151177_GSE183047.merged.SCT[,!(grepl("Tx", as.character(GSE151177_GSE183047.merged.SCT$orig.ident)))]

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

p_markerdot <- DotPlot(GSE151177_GSE183047.merged.SCT.filtered,
        features=as.character(unlist(major.marker.list)),
        group.by="seurat_clusters",
        assay="RNA",
        ) +
  theme(axis.text.x = element_text(angle = 45, hjust=1., face = "italic"),
        axis.text.y= element_text(size=10),
        axis.title = element_blank())
p_markerdot






skin.seuratObj.all <- SeuratDisk::LoadH5Seurat("data/singlecell/GSE173706_NatComm2023/GSE173706_prep3_addSubtype_231230.h5Seurat")
skin.seuratObj.all$cellidx <- rownames(skin.seuratObj.all@meta.data)

final_annot_df = fread("data/scDRS/celltype_final_annotation_241208.tsv", sep="\t", data.table=F)
rownames(final_annot_df) <- final_annot_df$Row.names

skin.seuratObj.all <- subset(skin.seuratObj.all, cells = final_annot_df$Row.names)
skin.seuratObj.all <- AddMetaData(skin.seuratObj.all, final_annot_df %>% dplyr::select(Annotation3))

anchors <- FindTransferAnchors(reference = skin.seuratObj.all, query = GSE151177_GSE183047.merged.SCT.filtered,
                               normalization.method = "SCT",
                                reference.assay = "SCT",
                               reference.reduction = "harmony",
                               query.assay = "SCT",
                               k.filter = NA
                                )

GSE151177_GSE183047.merged.SCT.mapquery <- MapQuery(anchorset = anchors,
                    query = GSE151177_GSE183047.merged.SCT.filtered,
                    reference = skin.seuratObj.all,
                    refdata = list(celltype = "Annotation3"),
                    reference.reduction = "harmony"
 )

GSE151177_GSE183047.merged.SCT.mapquery <- subset(GSE151177_GSE183047.merged.SCT.mapquery, predicted.celltype.score>0.50)

DimPlot(GSE151177_GSE183047.merged.SCT.mapquery, group.by="predicted.celltype")
