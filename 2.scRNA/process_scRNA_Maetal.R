library(Seurat)
library(SeuratDisk)
library(data.table)
library(dplyr)
library(ggplot2)
library(patchwork)
library(harmony)
library(biomaRt)
library(DoubletFinder)


datadir <- "data/singlecell/GSE173706_NatComm2023/"

dataset.fullnames <- grep(".csv.gz", list.files(datadir), value=T)
dataset.samplenames <- gsub(".csv.gz", "", dataset.fullnames)

GSE173706.expmat <- NULL
idx <- 0
for (tmpSample in dataset.samplenames) {
  idx <- idx + 1
  tmptmp <- fread(paste0(datadir, tmpSample, ".csv.gz"), sep=",", data.table=F)
  rownames(tmptmp) <- tmptmp$V1
  tmptmp <- tmptmp %>% select(-V1)
  colnames(tmptmp) <- paste0(tmpSample,"_",colnames(tmptmp))

  if (idx == 1) {
    GSE173706.expmat <- tmptmp
  } else {
    GSE173706.expmat <- cbind(GSE173706.expmat, tmptmp)
  }
}
GSE173706.expmat <- data.frame(GSE173706.expmat)

GSE173706.seurat <- CreateSeuratObject(GSE173706.expmat, project="GSE173706", min.cells=0, min.features=0)


mart <- useEnsembl("ensembl","hsapiens_gene_ensembl")
ensembl_hgnc_table <- getBM(c("ensembl_gene_id","hgnc_symbol"), "ensembl_gene_id", rownames(GSE173706.seurat), mart)
ensembl_hgnc_table <- ensembl_hgnc_table[!duplicated(ensembl_hgnc_table$ensembl_gene_id),]
rownames(ensembl_hgnc_table) <- ensembl_hgnc_table$ensembl_gene_id
ensembl_hgnc_table$hgnc_symbol <- ifelse(ensembl_hgnc_table$hgnc_symbol=="",
                                         ensembl_hgnc_table$ensembl_gene_id,
                                         ensembl_hgnc_table$hgnc_symbol)

GSE173706.seurat.hgnc <- ifelse(rownames(GSE173706.seurat) %in% rownames(ensembl_hgnc_table),
                                ensembl_hgnc_table[rownames(GSE173706.seurat), "hgnc_symbol"],
                                rownames(GSE173706.seurat))
GSE173706.seurat.hgnc.unique <- make.unique(GSE173706.seurat.hgnc, sep = "-")


RenameGenesSeurat <- function(obj, newnames) {
  RNA <- obj@assays$RNA
  if (nrow(RNA) == length(newnames)) {
    if (length(RNA@counts)) RNA@counts@Dimnames[[1]] <- newnames
    if (length(RNA@data)) RNA@data@Dimnames[[1]] <- newnames
    if (length(RNA@scale.data)) RNA@scale.data@Dimnames[[1]] <- newnames
  } else {"Unequal gene sets: nrow(RNA) != nrow(newnames)"}
  obj@assays$RNA <- RNA
  return(obj)
}

GSE173706.seurat <- RenameGenesSeurat(obj = GSE173706.seurat, newnames = GSE173706.seurat.hgnc.unique)
GSE173706.seurat[["percent.mt"]] <- PercentageFeatureSet(GSE173706.seurat, pattern = "^MT-")


GSE173706.seurat.list <- SplitObject(GSE173706.seurat, split.by = "orig.ident")

for (i in 1:length(GSE173706.seurat.list)) {
  print(i)
  GSE173706.seurat.list[[i]] <- GSE173706.seurat.list[[i]] %>% subset(nCount_RNA >= 500 & nFeature_RNA >= 100)
  GSE173706.seurat.list[[i]] <- GSE173706.seurat.list[[i]] %>% subset(percent.mt < 10)

  MAD.threshold <- 3
  countMAD <- mad(GSE173706.seurat.list[[i]]$nCount_RNA)
  countMedian <- median(GSE173706.seurat.list[[i]]$nCount_RNA)
  GSE173706.seurat.list[[i]]$nCount_MAD <- abs(GSE173706.seurat.list[[i]]$nCount_RNA - countMedian) / countMAD
  GSE173706.seurat.list[[i]] <- subset(GSE173706.seurat.list[[i]], nCount_MAD < MAD.threshold)

  GSE173706.seurat.list[[i]] <- CreateSeuratObject(counts = GSE173706.seurat.list[[i]]@assays$RNA@counts,
                                                    project=as.character(GSE173706.seurat.list[[i]]$orig.ident[1]),
                                                   meta.data=GSE173706.seurat.list[[i]]@meta.data)
}

GSE173706.seurat.list <- GSE173706.seurat.list[-grep("GSM5277176", names(GSE173706.seurat.list))]

save.image("data/singlecell/GSE173706_NatComm2023/temp_before_DoubletFinder_231219.RData")






for (i in 1:length(GSE173706.seurat.list)) {
  print(i)
  GSE173706.seurat.list[[i]] <- SCTransform(GSE173706.seurat.list[[i]])
  GSE173706.seurat.list[[i]] <- RunPCA(GSE173706.seurat.list[[i]])

  sweep.res.list_tmp <- paramSweep(GSE173706.seurat.list[[i]], PCs = 1:10, sct = TRUE, num.cores = 16)
  sweep.stats_tmp <- summarizeSweep(sweep.res.list_tmp, GT = FALSE)
  bcmvn_tmp <- find.pK(sweep.stats_tmp)

  BCmax.idx <- which.max(bcmvn_tmp$BCmetric)
  selected.pK <- as.numeric(as.character.factor(bcmvn_tmp[BCmax.idx,"pK"]))

  GSE173706.seurat.list[[i]] <- FindNeighbors(object = GSE173706.seurat.list[[i]], reduction = "pca")
  GSE173706.seurat.list[[i]] <- FindClusters(GSE173706.seurat.list[[i]], resolution=0.3)

  annotations <- GSE173706.seurat.list[[i]]$seurat_clusters
  homotypic.prop <- modelHomotypic(annotations)
  nExp_poi <- round(0.04*nrow(GSE173706.seurat.list[[i]]@meta.data))
  nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop))

  GSE173706.seurat.list[[i]] <- doubletFinder(GSE173706.seurat.list[[i]], PCs = 1:10, pN = 0.25, pK = selected.pK, nExp = nExp_poi, reuse.pANN = FALSE, sct = TRUE)

  tmp.pANN.column <- grep("pANN", colnames(GSE173706.seurat.list[[i]]@meta.data), value=T)

  GSE173706.seurat.list[[i]] <- doubletFinder(GSE173706.seurat.list[[i]], PCs = 1:10, pN = 0.25, pK = selected.pK, nExp = nExp_poi.adj, sct = TRUE)
}

save.image("data/singlecell/GSE173706_NatComm2023/temp_after_DoubletFinder_231219.RData")






GSE173706.seurat.list.filtered <- lapply(GSE173706.seurat.list,
                                         function(x) {
                                           tmp.colname <- colnames(x@meta.data)[ncol(x@meta.data)]
                                           x <- x[,x[[tmp.colname]]=="Singlet"]
                                           return(x)
                                         })

GSE173706.seurat.merged <- merge(x=GSE173706.seurat.list.filtered[[1]], y=GSE173706.seurat.list.filtered[-1])

GSE173706.seurat.merged.SCT <- GSE173706.seurat.merged %>%
                                NormalizeData() %>%
                                SCTransform(vars.to.regress = c("percent.mt"))

GSE173706.seurat.merged.SCT <- RunPCA(GSE173706.seurat.merged.SCT, assay = "SCT", npcs = 30)

GSE173706.seurat.merged.SCT <- RunHarmony(GSE173706.seurat.merged.SCT,
				group.by.vars = "orig.ident", dims.use=1:30,
				assay.use = "SCT", plot_convergence = TRUE, lambda=NULL)

tmptissuetype <- unlist(lapply(colnames(GSE173706.seurat.merged.SCT), function(x) strsplit(x, split="_")[[1]][2]))
tmptissuetype <- unlist(lapply(tmptissuetype, function(x) strsplit(x, split="\\.")[[1]][1]))
GSE173706.seurat.merged.SCT$tissuetype <- tmptissuetype

GSE173706.seurat.merged.SCT <- RunUMAP(GSE173706.seurat.merged.SCT, reduction = "harmony", assay = "SCT", dims = 1:20)
GSE173706.seurat.merged.SCT <- FindNeighbors(object = GSE173706.seurat.merged.SCT, dims=1:20, reduction = "harmony")
GSE173706.seurat.merged.SCT <- FindClusters(GSE173706.seurat.merged.SCT, resolution = c(0.4, 0.6, 0.8))






chunk.list <- list(
                Cluster1=c(0, 1, 3, 4, 6, 7, 9, 10, 13, 14, 16, 22),
                Cluster2=c(2, 12),
                Cluster3=c(5),
                Cluster4=c(8),
                Cluster5=c(11, 19),
                Cluster6=c(15),
                Cluster7=c(17),
                Cluster8=c(18),
                Cluster9=c(20),
                Cluster10=c(21),
                Cluster11=c(23)
)

GSE173706.seurat.merged.SCT$Chunk <- "NaN"
for (tmpName in names(chunk.list)) {
  GSE173706.seurat.merged.SCT$Chunk <- ifelse(GSE173706.seurat.merged.SCT$SCT_snn_res.0.8 %in% chunk.list[[tmpName]],
                                              tmpName, GSE173706.seurat.merged.SCT$Chunk)
}
GSE173706.seurat.merged.SCT$Chunk <- factor(GSE173706.seurat.merged.SCT$Chunk, levels=paste0("Cluster", 1:11))


DefaultAssay(GSE173706.seurat.merged.SCT) <- "RNA"
GSE173706.seurat.merged.SCT <- GSE173706.seurat.merged.SCT %>% NormalizeData()
GSE173706.seurat.merged.SCT <- ScaleData(GSE173706.seurat.merged.SCT)

marker.list <- list(
  Keratinocyte=c("KRT14", "KRT1", "DMKN"),
  Melanocyte=c("DCT", "TYRP1", "PMEL"),
  Eccrine_gland=c("SCGB1D2", "PIP", "SCGB1B2P"),
  Endothelial=c("DCD", "CLDN5", "FABP4"),
  Fibroblast=c("DCN", "COL1A1", "CFD"),
  Smooth_muscle=c("TAGLN", "ACTA2", "MYL9"),
  Nerve_cell=c("MPZ", "PLP1", "S100B"),
  T_cell=c("CD3D", "IL32", "CXCR4"),
  Myeloid=c("HLA-DRA", "CD74", "LYZ"),
  Mast_cell=c("TPSAB1", "CPA3", "CTSG")
)
DotPlot(GSE173706.seurat.merged.SCT, features=as.character(unlist(marker.list)), group.by="Chunk", assay="RNA", col.max=2.5) +
  theme(axis.text.x = element_text(angle = 45, hjust=1.))

celltype.list <- list(
                    Keratinocyte=c("Cluster1"),
                    Melanocyte=c("Cluster6"),
                    Eccrine_gland=c("Cluster8"),
                    Endothelial=c("Cluster4", "Cluster10"),
                    Fibroblast=c("Cluster2"),
                    Smooth_muscle=c("Cluster5"),
                    Nerve_cell=c("Cluster11"),
                    T_cell=c("Cluster3"),
                    Myeloid=c("Cluster7"),
                    Mast_cell=c("Cluster9")
                  )

GSE173706.seurat.merged.SCT$Celltype <- "NaN"
for (tmpName in names(celltype.list)) {
  GSE173706.seurat.merged.SCT$Celltype <- ifelse(GSE173706.seurat.merged.SCT$Chunk %in% celltype.list[[tmpName]],
                                              tmpName, GSE173706.seurat.merged.SCT$Celltype)
}
GSE173706.seurat.merged.SCT$Celltype2 <- factor(GSE173706.seurat.merged.SCT$Celltype, levels=names(celltype.list))

celltype.seurat.merged <- GSE173706.seurat.merged.SCT
saveRDS(celltype.seurat.merged, "data/singlecell/GSE173706_NatComm2023/celltype.seurat.merged.rda")






tmptmp.myeloid <- celltype.seurat.merged %>% subset(Celltype == "Myeloid")
DefaultAssay(tmptmp.myeloid) <- "RNA"
tmptmp.myeloid <- SCTransform(tmptmp.myeloid, vars.to.regress = c("percent.mt"), new.assay.name = "SCT_celltype")
DefaultAssay(tmptmp.myeloid) <- "SCT_celltype"

tmptmp.myeloid <- RunPCA(tmptmp.myeloid, assay = "SCT_celltype", npcs = 30,
                  reduction.name="pca_celltype",
                reduction.key = "pca_celltype_")

tmptmp.myeloid <- RunHarmony(tmptmp.myeloid,
			group.by.vars = "orig.ident", dims.use=1:30,
			assay.use = "SCT_celltype", reduction.use="pca_celltype",
			plot_convergence = TRUE, reduction.save="harmony_celltype")

tmptmp.myeloid <- FindNeighbors(object = tmptmp.myeloid, dims=1:20, reduction = "harmony_celltype")

tmptmp.myeloid <- RunUMAP(tmptmp.myeloid,
                  reduction.name="umap_celltype",
                   reduction = "harmony_celltype", assay = "SCT_celltype", dims = 1:20)

tmptmp.myeloid <- FindClusters(tmptmp.myeloid, resolution = 0.1)
tmptmp.myeloid$Celltype_subtype <- paste0(tmptmp.myeloid$Celltype, "_", tmptmp.myeloid$seurat_clusters)

DimPlot(tmptmp.myeloid, group.by="Celltype_subtype", reduction="umap_celltype", label=T, label.size=4) + ggtitle("Myeloid clusters")

tmptmp.myeloid.markers <- FindAllMarkers(tmptmp.myeloid, features=rownames(tmptmp.myeloid), assay="SCT_celltype", slot="data", min.pct=0.1,
                                         only.pos=TRUE, recorrect_umi=FALSE)

tmptmp.myeloid@meta.data <- tmptmp.myeloid@meta.data %>%
                                        mutate(annotation_myeloid=dplyr::case_when(
                                            Celltype_subtype == "Myeloid_0" ~ "Myeloid_c0_cDC1_HSPA1B",
                                            Celltype_subtype == "Myeloid_1" ~ "Myeloid_c1_cDC2B_EREG",
                                            Celltype_subtype == "Myeloid_2" ~ "Myeloid_c2_LC_CD207",
                                            Celltype_subtype == "Myeloid_3" ~ "Myeloid_c3_PVM_RNASE1",
                                            Celltype_subtype == "Myeloid_4" ~ "Myeloid_c4_cDC2A_LAMP3",
                                            Celltype_subtype == "Myeloid_5" ~ "Myeloid_c5_cycling_MKI67",
                                            Celltype_subtype == "Myeloid_6" ~ "Myeloid_c6_CD16+DC_LGALS7",
                                            Celltype_subtype == "Myeloid_7" ~ "Myeloid_c7_KRT1",
                                            Celltype_subtype == "Myeloid_8" ~ "Myeloid_c8_PRRX1"
                                          ))






tmptmp.T <- celltype.seurat.merged %>% subset(Celltype == "T_cell")
DefaultAssay(tmptmp.T) <- "RNA"
tmptmp.T <- SCTransform(tmptmp.T, vars.to.regress = c("percent.mt"), new.assay.name = "SCT_celltype")
DefaultAssay(tmptmp.T) <- "SCT_celltype"

tmptmp.T <- RunPCA(tmptmp.T, assay = "SCT_celltype", npcs = 30,
                  reduction.name="pca_celltype",
                reduction.key = "pca_celltype_")

tmptmp.T <- RunHarmony(tmptmp.T,
			group.by.vars = "orig.ident", dims.use=1:30,
			assay.use = "SCT_celltype", reduction.use="pca_celltype",
			plot_convergence = TRUE, reduction.save="harmony_celltype")

tmptmp.T <- FindNeighbors(object = tmptmp.T, dims=1:20, reduction = "harmony_celltype")

tmptmp.T <- RunUMAP(tmptmp.T,
                  reduction.name="umap_celltype",
                   reduction = "harmony_celltype", assay = "SCT_celltype", dims = 1:20)

tmptmp.T <- FindClusters(tmptmp.T, resolution = 0.1)
tmptmp.T$Celltype_subtype <- paste0(tmptmp.T$Celltype, "_", tmptmp.T$seurat_clusters)

DimPlot(tmptmp.T, group.by="Celltype_subtype", reduction="umap_celltype", label=T, label.size=4) + ggtitle("T cell clusters")

tmptmp.T.markers <- FindAllMarkers(tmptmp.T, features=rownames(tmptmp.T), assay="SCT_celltype", slot="data", min.pct=0.1,
                                         only.pos=TRUE, recorrect_umi=FALSE)

tmptmp.T@meta.data <- tmptmp.T@meta.data %>%
                            mutate(annotation_T=dplyr::case_when(
                                Celltype_subtype == "T_cell_0" ~ "T_c0_Th_IL32",
                                Celltype_subtype == "T_cell_1" ~ "T_c1_Tcm_FTH1",
                                Celltype_subtype == "T_cell_2" ~ "T_c2_Th_HSPA1A",
                                Celltype_subtype == "T_cell_3" ~ "T_c3_Tc17_CCL20",
                                Celltype_subtype == "T_cell_4" ~ "T_c4_CCL27",
                                Celltype_subtype == "T_cell_5" ~ "T_c5_IFIT3",
                                Celltype_subtype == "T_cell_6" ~ "T_c6_cycling_MKI67",
                                Celltype_subtype == "T_cell_7" ~ "T_c7_TIMP3"
                              ))






tmptmp.EC <- celltype.seurat.merged %>% subset(Celltype == "Endothelial")
DefaultAssay(tmptmp.EC) <- "RNA"
tmptmp.EC <- SCTransform(tmptmp.EC, vars.to.regress = c("percent.mt"), new.assay.name = "SCT_celltype")
DefaultAssay(tmptmp.EC) <- "SCT_celltype"

tmptmp.EC <- RunPCA(tmptmp.EC, assay = "SCT_celltype", npcs = 30,
                  reduction.name="pca_celltype",
                reduction.key = "pca_celltype_")

tmptmp.EC <- RunHarmony(tmptmp.EC,
			group.by.vars = "orig.ident", dims.use=1:30,
			assay.use = "SCT_celltype", reduction.use="pca_celltype",
			plot_convergence = TRUE, reduction.save="harmony_celltype")

tmptmp.EC <- FindNeighbors(object = tmptmp.EC, dims=1:20, reduction = "harmony_celltype")

tmptmp.EC <- RunUMAP(tmptmp.EC,
                  reduction.name="umap_celltype",
                   reduction = "harmony_celltype", assay = "SCT_celltype", dims = 1:20)

tmptmp.EC <- FindClusters(tmptmp.EC, resolution = 0.1)
tmptmp.EC$Celltype_subtype <- paste0(tmptmp.EC$Celltype, "_", tmptmp.EC$seurat_clusters)

DimPlot(tmptmp.EC, group.by="Celltype_subtype", reduction="umap_celltype", label=T, label.size=4) + ggtitle("EC clusters")

tmptmp.EC.markers <- FindAllMarkers(tmptmp.EC, features=rownames(tmptmp.EC), assay="SCT_celltype", slot="data", min.pct=0.1,
                                         only.pos=TRUE, recorrect_umi=FALSE)

tmptmp.EC@meta.data <- tmptmp.EC@meta.data %>%
                                        mutate(annotation_EC=dplyr::case_when(
                                            Celltype_subtype == "Endothelial_0" ~ "EC_c0_AQP1",
                                            Celltype_subtype == "Endothelial_1" ~ "EC_c1_CDKN1A",
                                            Celltype_subtype == "Endothelial_2" ~ "EC_c2_SEMA3G",
                                            Celltype_subtype == "Endothelial_3" ~ "EC_c3_CCL21",
                                            Celltype_subtype == "Endothelial_4" ~ "EC_c4_LGALS7",
                                            Celltype_subtype == "Endothelial_5" ~ "EC_c5_PDGFRB"
                                          ))






tmptmp.FB <- celltype.seurat.merged %>% subset(Celltype == "Fibroblast")
DefaultAssay(tmptmp.FB) <- "RNA"
tmptmp.FB <- SCTransform(tmptmp.FB, vars.to.regress = c("percent.mt"), new.assay.name = "SCT_celltype")
DefaultAssay(tmptmp.FB) <- "SCT_celltype"

tmptmp.FB <- RunPCA(tmptmp.FB, assay = "SCT_celltype", npcs = 30,
                  reduction.name="pca_celltype",
                reduction.key = "pca_celltype_")

tmptmp.FB <- RunHarmony(tmptmp.FB,
			group.by.vars = "orig.ident", dims.use=1:30,
			assay.use = "SCT_celltype", reduction.use="pca_celltype",
			plot_convergence = TRUE, reduction.save="harmony_celltype")

tmptmp.FB <- FindNeighbors(object = tmptmp.FB, dims=1:20, reduction = "harmony_celltype")

tmptmp.FB <- RunUMAP(tmptmp.FB,
                  reduction.name="umap_celltype",
                   reduction = "harmony_celltype", assay = "SCT_celltype", dims = 1:20)

tmptmp.FB <- FindClusters(tmptmp.FB, resolution = 0.1)
tmptmp.FB$Celltype_subtype <- paste0(tmptmp.FB$Celltype, "_", tmptmp.FB$seurat_clusters)

DimPlot(tmptmp.FB, group.by="Celltype_subtype", reduction="umap_celltype", label=T, label.size=4) + ggtitle("FiB clusters")

tmptmp.FB.markers <- FindAllMarkers(tmptmp.FB, features=rownames(tmptmp.FB), assay="SCT_celltype", slot="data", min.pct=0.1,
                                         only.pos=TRUE, recorrect_umi=FALSE)

tmptmp.FB@meta.data <- tmptmp.FB@meta.data %>%
                                        mutate(annotation_FB=dplyr::case_when(
                                            Celltype_subtype == "Fibroblast_0" ~ "FB_c0_APOE",
                                            Celltype_subtype == "Fibroblast_1" ~ "FB_c1_PI16",
                                            Celltype_subtype == "Fibroblast_2" ~ "FB_c2_APCDD1",
                                            Celltype_subtype == "Fibroblast_3" ~ "FB_c3_NR4A1",
                                            Celltype_subtype == "Fibroblast_4" ~ "FB_c4_COL11A1",
                                            Celltype_subtype == "Fibroblast_5" ~ "FB_c5_LGALS7B",
                                          ))






saveRDS(tmptmp.T, "data/scDRS/240929_celltype_reannot/Tcell_annotated_object_240929.rds")
saveRDS(tmptmp.myeloid, "data/scDRS/240929_celltype_reannot/myeloid_annotated_object_240929.rds")

saveRDS(tmptmp.EC, "data/scDRS/240929_celltype_reannot/EC_annotated_object_240929.rds")
saveRDS(tmptmp.FB, "data/scDRS/240929_celltype_reannot/FB_annotated_object_240929.rds")


celltype.seurat.merged$cellidx <- colnames(celltype.seurat.merged)

tmptmp.T$cellidx <- colnames(tmptmp.T)
tmptmp.myeloid$cellidx <- colnames(tmptmp.myeloid)
tmptmp.EC$cellidx <- colnames(tmptmp.EC)
tmptmp.FB$cellidx <- colnames(tmptmp.FB)


tmp.reannotations <- left_join(celltype.seurat.merged@meta.data %>% select(cellidx), tmptmp.T@meta.data %>% select(cellidx, annotation_T), by="cellidx")
tmp.reannotations <- left_join(tmp.reannotations, tmptmp.myeloid@meta.data %>% select(cellidx, annotation_myeloid), by="cellidx")
tmp.reannotations <- left_join(tmp.reannotations, tmptmp.EC@meta.data %>% select(cellidx, annotation_EC), by="cellidx")
tmp.reannotations <- left_join(tmp.reannotations, tmptmp.FB@meta.data %>% select(cellidx, annotation_FB), by="cellidx")

tmp.reannotations <- tmp.reannotations %>%
                        mutate(reannotation=dplyr::case_when(!is.na(annotation_T) ~ annotation_T,
                                                           !is.na(annotation_myeloid) ~ annotation_myeloid,
                                                           !is.na(annotation_EC) ~ annotation_EC,
                                                           !is.na(annotation_FB) ~ annotation_FB,
                                                           .default = NA))

celltype.seurat.merged@meta.data <- left_join(celltype.seurat.merged@meta.data,
                                              tmp.reannotations %>% select(cellidx, reannotation),
                                              by="cellidx")

celltype.seurat.merged@meta.data$Celltype_subtype2 <- ifelse(
  !is.na(celltype.seurat.merged@meta.data$reannotation), celltype.seurat.merged@meta.data$reannotation,
  celltype.seurat.merged@meta.data$Celltype_subtype
)

saveRDS(celltype.seurat.merged, "data/scDRS/240929_celltype_reannot/All_reannotated_object_240929.rds")






skin.seuratObj.all <- readRDS("data/scDRS/240929_celltype_reannot/All_reannotated_object_240929.rds")

skin.seuratObj.all$Annotation2 <- skin.seuratObj.all$Celltype_subtype2
skin.seuratObj.all$Annotation2 <- gsub("Eccrine_gland", "EG", skin.seuratObj.all$Annotation2)
skin.seuratObj.all$Annotation2 <- gsub("Melanocyte", "MEL", skin.seuratObj.all$Annotation2)
skin.seuratObj.all$Annotation2 <- gsub("Keratinocyte", "KER", skin.seuratObj.all$Annotation2)
skin.seuratObj.all$Annotation2 <- gsub("Smooth_muscle", "SM", skin.seuratObj.all$Annotation2)
skin.seuratObj.all$Annotation2 <- gsub("Nerve_cell", "NC", skin.seuratObj.all$Annotation2)
skin.seuratObj.all$Annotation2 <- gsub("Mast_cell", "MC", skin.seuratObj.all$Annotation2)
skin.seuratObj.all$Annotation2 <- gsub("Myeloid", "MYE", skin.seuratObj.all$Annotation2)
skin.seuratObj.all$Annotation2 <- sub("_(#*)", "_c", skin.seuratObj.all$Annotation2)
skin.seuratObj.all$Annotation2 <- sub("cc", "c", skin.seuratObj.all$Annotation2)


skin.seuratObj.EG <- skin.seuratObj.all %>% subset(cells = skin.seuratObj.all@meta.data %>% filter(grepl("EG_", Annotation2)) %>% rownames())

skin.seuratObj.EG <- RunPCA(skin.seuratObj.EG, assay = "SCT", npcs = 30,
                  reduction.name="pca_celltype",
                reduction.key = "pca_celltype_")

skin.seuratObj.EG <- RunHarmony(skin.seuratObj.EG,
			group.by.vars = "orig.ident", dims.use=1:30,
			assay.use = "SCT", reduction.use="pca_celltype",
			plot_convergence = TRUE, reduction.save="harmony_celltype")

skin.seuratObj.EG <- FindNeighbors(object = skin.seuratObj.EG, dims=1:20, reduction = "harmony_celltype")

skin.seuratObj.EG <- RunUMAP(skin.seuratObj.EG,
                  reduction.name="umap_celltype",
                   reduction = "harmony_celltype", assay = "SCT", dims = 1:20)

DefaultAssay(skin.seuratObj.EG) <- "SCT"
skin.seuratObj.EG <- FindClusters(skin.seuratObj.EG, resolution = 0.1)

DimPlot(skin.seuratObj.EG, reduction="umap",
        cols=as.character(sapply(c(-0.4, -0.2, 0.0, 0.2, 0.4, 0.6), function(x) darken(cell_type_colors_2["Eccrine gland"], x))),
        split.by="seurat_clusters", ncol = 3)

skin.seuratObj.EG <- skin.seuratObj.EG %>% subset(subset = seurat_clusters != 1)

EG.markers <- FindAllMarkers(skin.seuratObj.EG, assay = "SCT", features=rownames(skin.seuratObj.EG),
               min.pct=0.1, only.pos = T)

EG.markers %>% filter(p_val_adj < 0.01) %>% group_by(cluster) %>% top_n(5, avg_log2FC)

skin.seuratObj.EG$EG_annotation <- case_when(skin.seuratObj.EG$seurat_clusters == 0 ~ "EG_c0_CHP2",
                                             skin.seuratObj.EG$seurat_clusters == 2 ~ "EG_c1_NCALD",
                                             skin.seuratObj.EG$seurat_clusters == 3 ~ "EG_c2_SCGB1B2P",
                                             skin.seuratObj.EG$seurat_clusters == 4 ~ "EG_c3_CDA",
                                             skin.seuratObj.EG$seurat_clusters == 5 ~ "EG_c4_KRT85")
table(skin.seuratObj.EG$EG_annotation)






skin.seuratObj.SM <- skin.seuratObj.all %>% subset(cells = skin.seuratObj.all@meta.data %>% filter(grepl("SM_", Annotation2)) %>% rownames())

skin.seuratObj.SM <- RunPCA(skin.seuratObj.SM, assay = "SCT", npcs = 30,
                  reduction.name="pca_celltype",
                reduction.key = "pca_celltype_")

skin.seuratObj.SM <- RunHarmony(skin.seuratObj.SM,
			group.by.vars = "orig.ident", dims.use=1:30,
			assay.use = "SCT", reduction.use="pca_celltype",
			plot_convergence = TRUE, reduction.save="harmony_celltype")

skin.seuratObj.SM <- FindNeighbors(object = skin.seuratObj.SM, dims=1:20, reduction = "harmony_celltype")

skin.seuratObj.SM <- RunUMAP(skin.seuratObj.SM,
                  reduction.name="umap_celltype",
                   reduction = "harmony_celltype", assay = "SCT", dims = 1:20)

DefaultAssay(skin.seuratObj.SM) <- "SCT"
skin.seuratObj.SM <- FindClusters(skin.seuratObj.SM, resolution = 0.1)

DimPlot(skin.seuratObj.SM, reduction="umap_celltype",
        cols=as.character(sapply(c(-0.4,0.0,0.4), function(x) darken(cell_type_colors_2["Smooth muscle"], x))),
        split.by="seurat_clusters", ncol = 3)

SM.markers <- FindAllMarkers(skin.seuratObj.SM, assay = "SCT", features=rownames(skin.seuratObj.SM),
               min.pct=0.1, only.pos = T)

SM.markers %>% filter(p_val_adj < 0.01) %>% group_by(cluster) %>% top_n(5, avg_log2FC)

skin.seuratObj.SM$SM_annotation <- case_when(
                                    skin.seuratObj.SM$seurat_clusters == 0 ~ "SM_c0_CD36",
                                    skin.seuratObj.SM$seurat_clusters == 1 ~ "SM_c1_RERGL",
                                    skin.seuratObj.SM$seurat_clusters == 2 ~ "SM_c2_PCP4",
                                    )
table(skin.seuratObj.SM$SM_annotation)






skin.seuratObj.KER <- skin.seuratObj.all %>% subset(cells = skin.seuratObj.all@meta.data %>% filter(grepl("KER_", Annotation2)) %>% rownames())

skin.seuratObj.KER <- RunPCA(skin.seuratObj.KER, assay = "SCT", npcs = 30,
                  reduction.name="pca_celltype",
                reduction.key = "pca_celltype_")

skin.seuratObj.KER <- RunHarmony(skin.seuratObj.KER,
			group.by.vars = "orig.ident", dims.use=1:30,
			assay.use = "SCT", reduction.use="pca_celltype",
			plot_convergence = TRUE, reduction.save="harmony_celltype")

skin.seuratObj.KER <- FindNeighbors(object = skin.seuratObj.KER, dims=1:20, reduction = "harmony_celltype")

skin.seuratObj.KER <- RunUMAP(skin.seuratObj.KER,
                  reduction.name="umap_celltype",
                   reduction = "harmony_celltype", assay = "SCT", dims = 1:20)

DefaultAssay(skin.seuratObj.KER) <- "SCT"
skin.seuratObj.KER <- FindClusters(skin.seuratObj.KER, resolution = 0.1)

DimPlot(skin.seuratObj.KER, reduction="umap_celltype",
        cols=as.character(sapply(c(-0.4, -0.2, 0.0, 0.2, 0.4), function(x) darken(cell_type_colors_2["Keratinocyte"], x))),
        split.by="seurat_clusters", ncol = 3)

KER.markers <- FindAllMarkers(skin.seuratObj.KER, assay = "SCT", features=rownames(skin.seuratObj.KER),
               min.pct=0.1, only.pos = T)

KER.markers %>% filter(p_val_adj < 0.01) %>% group_by(cluster) %>% top_n(5, avg_log2FC)

skin.seuratObj.KER$KER_annotation <- case_when(
                                    skin.seuratObj.KER$seurat_clusters == 0 ~ "KER_c0_APOE",
                                    skin.seuratObj.KER$seurat_clusters == 1 ~ "KER_c1_KRT15",
                                    skin.seuratObj.KER$seurat_clusters == 2 ~ "KER_c2_SERPINB4",
                                    skin.seuratObj.KER$seurat_clusters == 3 ~ "KER_c3_UBE2C",
                                    skin.seuratObj.KER$seurat_clusters == 4 ~ "KER_c4_FLG"
                                    )
table(skin.seuratObj.KER$KER_annotation)






skin.seuratObj.MC <- skin.seuratObj.all %>% subset(cells = skin.seuratObj.all@meta.data %>% filter(grepl("MC_", Annotation2)) %>% rownames())

Idents(skin.seuratObj.MC) <- skin.seuratObj.MC$Annotation2
DefaultAssay(skin.seuratObj.MC) <- "SCT"
MC.markers <- FindAllMarkers(skin.seuratObj.MC, assay = "SCT", features=rownames(skin.seuratObj.MC),
               min.pct=0.1, only.pos = T)

MC.markers %>% filter(p_val_adj < 0.01) %>% group_by(cluster) %>% top_n(5, avg_log2FC)

skin.seuratObj.MC$MC_annotation <- case_when(
                                    skin.seuratObj.MC$Annotation2 == "MC_c0" ~ "MC_c0_CREM",
                                    skin.seuratObj.MC$Annotation2 == "MC_c1" ~ "MC_c1_DNAJB1",
                                    skin.seuratObj.MC$Annotation2 == "MC_c2" ~ "MC_c2_DSG3",
                                    skin.seuratObj.MC$Annotation2 == "MC_c3" ~ "MC_c3_XCL1")
table(skin.seuratObj.MC$MC_annotation)






skin.seuratObj.NC <- skin.seuratObj.all %>% subset(cells = skin.seuratObj.all@meta.data %>% filter(grepl("NC_", Annotation2)) %>% rownames())

Idents(skin.seuratObj.NC) <- skin.seuratObj.NC$Annotation2
DefaultAssay(skin.seuratObj.NC) <- "SCT"
NC.markers <- FindAllMarkers(skin.seuratObj.NC, assay = "SCT", features=rownames(skin.seuratObj.NC),
               min.pct=0.1, only.pos = T)

NC.markers %>% filter(p_val_adj < 0.01) %>% group_by(cluster) %>% top_n(5, avg_log2FC)

skin.seuratObj.NC$NC_annotation <- case_when(
                                    skin.seuratObj.NC$Annotation2 == "NC_c0" ~ "NC_c0_SCN7A",
                                    skin.seuratObj.NC$Annotation2 == "NC_c1" ~ "NC_c1_PRX",
                                    skin.seuratObj.NC$Annotation2 == "NC_c2" ~ "NC_c2_EMID1")
table(skin.seuratObj.NC$NC_annotation)






skin.seuratObj.MEL <- skin.seuratObj.all %>% subset(cells = skin.seuratObj.all@meta.data %>% filter(grepl("MEL_", Annotation2)) %>% rownames())

Idents(skin.seuratObj.MEL) <- skin.seuratObj.MEL$Annotation2
DefaultAssay(skin.seuratObj.MEL) <- "SCT"
MEL.markers <- FindAllMarkers(skin.seuratObj.MEL, assay = "SCT", features=rownames(skin.seuratObj.MEL),
               min.pct=0.1, only.pos = T)

MEL.markers %>% filter(p_val_adj < 0.01) %>% group_by(cluster) %>% top_n(5, avg_log2FC)

skin.seuratObj.MEL$MEL_annotation <- case_when(
                                    skin.seuratObj.MEL$Annotation2 == "MEL_c0" ~ "MEL_c0_CYP1B1",
                                    skin.seuratObj.MEL$Annotation2 == "MEL_c1" ~ "MEL_c1_DPP4",
                                    skin.seuratObj.MEL$Annotation2 == "MEL_c2" ~ "MEL_c2_JUN",
                                    skin.seuratObj.MEL$Annotation2 == "MEL_c3" ~ "MEL_c3_CXCL1",
                                    skin.seuratObj.MEL$Annotation2 == "MEL_c4" ~ "MEL_c4_TP63",
                                    skin.seuratObj.MEL$Annotation2 == "MEL_c5" ~ "MEL_c5_CLEC14A")
table(skin.seuratObj.MEL$MEL_annotation)


saveRDS(skin.seuratObj.KER, "Manuscript/data/skin.seuratObj.KER_reannotated_241206.rda")
saveRDS(skin.seuratObj.MC, "Manuscript/data/skin.seuratObj.MC_reannotated_241206.rda")
saveRDS(skin.seuratObj.NC, "Manuscript/data/skin.seuratObj.NC_reannotated_241206.rda")
saveRDS(skin.seuratObj.MEL, "Manuscript/data/skin.seuratObj.MEL_reannotated_241206.rda")
saveRDS(skin.seuratObj.EG, "Manuscript/data/skin.seuratObj.EG_reannotated_241206.rda")
saveRDS(skin.seuratObj.SM, "Manuscript/data/skin.seuratObj.SM_reannotated_241206.rda")






updated_annotations <- c(skin.seuratObj.KER$KER_annotation, skin.seuratObj.MC$MC_annotation, skin.seuratObj.NC$NC_annotation,
                         skin.seuratObj.MEL$MEL_annotation, skin.seuratObj.EG$EG_annotation, skin.seuratObj.SM$SM_annotation)

skin.seuratObj.all@meta.data <- merge(skin.seuratObj.all@meta.data, data.frame(New_Annot=updated_annotations),
                          by = 'row.names', all = TRUE)

rownames(skin.seuratObj.all@meta.data) <- skin.seuratObj.all@meta.data$Row.names
skin.seuratObj.all@meta.data$Annotation3 <- skin.seuratObj.all@meta.data$New_Annot

skin.seuratObj.all@meta.data$Annotation3 <- ifelse(grepl("EC_|FB_|MYE_|T_", skin.seuratObj.all@meta.data$Annotation2),
                                                   skin.seuratObj.all@meta.data$Annotation2,
                                                   skin.seuratObj.all@meta.data$Annotation3)

skin.seuratObj.all.filtered <- skin.seuratObj.all %>% subset(cells = rownames(skin.seuratObj.all@meta.data %>% filter(!is.na(Annotation3))))

table(skin.seuratObj.all.filtered$Annotation3)

fwrite(skin.seuratObj.all.filtered@meta.data[,c("Row.names", "orig.ident", "tissuetype", "Annotation3")],
       "data/scDRS/celltype_final_annotation_241208.tsv",
       sep="\t", row.names = F)
