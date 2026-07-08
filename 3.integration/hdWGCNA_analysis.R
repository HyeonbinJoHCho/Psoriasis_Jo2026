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
library(WGCNA)
library(hdWGCNA)


skin.seuratObj.MYE.prep <- readRDS("codes/scDRS/240929_celltype_reannot/myeloid_annotated_object_240929.rds")
skin.seuratObj.T.prep <- readRDS("codes/scDRS/240929_celltype_reannot/Tcell_annotated_object_240929.rds")






DefaultAssay(skin.seuratObj.MYE.prep) <- "RNA"
skin.seuratObj.MYE.prep <- NormalizeData(skin.seuratObj.MYE.prep)
skin.seuratObj.MYE.prep <- ScaleData(skin.seuratObj.MYE.prep)

wgcna.MYE.seurat <- SetupForWGCNA(
  skin.seuratObj.MYE.prep,
  gene_select = "custom",
  features=rownames(skin.seuratObj.MYE.prep),
  wgcna_name = "Myeloid_hdWGCNA"
)

wgcna.MYE.seurat <- MetacellsByGroups(
  seurat_obj = wgcna.MYE.seurat,
  group.by = c("Celltype"),
  reduction = 'harmony_celltype',
  k = 25,
  max_shared = 10,
  ident.group = 'Celltype'
)

wgcna.MYE.seurat <- NormalizeMetacells(wgcna.MYE.seurat)

wgcna.MYE.seurat <- SetDatExpr(
  wgcna.MYE.seurat,
  group_name = "Myeloid",
  group.by='Celltype',
  assay = 'RNA',
  layer = 'data'
)

wgcna.MYE.seurat <- TestSoftPowers(
  wgcna.MYE.seurat,
  networkType = 'signed'
)
plot_list <- PlotSoftPowers(wgcna.MYE.seurat)
wrap_plots(plot_list, ncol=2)

wgcna.MYE.seurat <- ConstructNetwork(
  wgcna.MYE.seurat,
  tom_name = 'Myeloid'
)
PlotDendrogram(wgcna.MYE.seurat, main='Myeloid hdWGCNA Dendrogram')

wgcna.MYE.seurat <- ModuleEigengenes(
 wgcna.MYE.seurat,
 verbose=F
)

GetModules(wgcna.MYE.seurat) %>% group_by(module) %>% summarise(num_genes=n()) %>% arrange(desc(num_genes))
GetModules(wgcna.MYE.seurat) %>% mutate(isCandidate=ifelse(gene_name %in% SMR_signif_genes, 1, 0)) %>% group_by(module) %>% summarise(cnt=sum(isCandidate)) %>% arrange(desc(cnt))

wgcna.MYE.seurat$module_yellow <- GetMEs(wgcna.MYE.seurat) %>% pull(yellow) %>% as.numeric()
FeaturePlot(wgcna.MYE.seurat, features="module_yellow", reduction="umap_celltype", pt.size=0.2) +
  scale_color_viridis_c(option="turbo") + umap_theme()

saveRDS(wgcna.MYE.seurat,
        "results/METAL/UKB_EURHGG_FinnGen_23andMe/hdWGCNA/wgcna.MYE.seurat_pt1.rds")






DefaultAssay(skin.seuratObj.T.prep) <- "RNA"
skin.seuratObj.T.prep <- NormalizeData(skin.seuratObj.T.prep)
skin.seuratObj.T.prep <- ScaleData(skin.seuratObj.T.prep)

wgcna.T.seurat <- SetupForWGCNA(
  skin.seuratObj.T.prep,
  gene_select = "custom",
  features=rownames(skin.seuratObj.T.prep),
  wgcna_name = "T_hdWGCNA"
)

wgcna.T.seurat <- MetacellsByGroups(
  seurat_obj = wgcna.T.seurat,
  group.by = c("Celltype"),
  reduction = 'harmony_celltype',
  k = 25,
  max_shared = 10,
  ident.group = 'Celltype'
)

wgcna.T.seurat <- NormalizeMetacells(wgcna.T.seurat)

wgcna.T.seurat <- SetDatExpr(
  wgcna.T.seurat,
  group_name = "T_cell",
  group.by='Celltype',
  assay = 'RNA',
  layer = 'data'
)

wgcna.T.seurat <- TestSoftPowers(
  wgcna.T.seurat,
  networkType = 'signed'
)
plot_list <- PlotSoftPowers(wgcna.T.seurat)
wrap_plots(plot_list, ncol=2)

wgcna.T.seurat <- ConstructNetwork(
  wgcna.T.seurat,
  tom_name = 'T_cell'
)
PlotDendrogram(wgcna.T.seurat, main='T_cell hdWGCNA Dendrogram')

wgcna.T.seurat <- ModuleEigengenes(
 wgcna.T.seurat,
 verbose=F
)

GetModules(wgcna.T.seurat) %>% group_by(module) %>% summarise(num_genes=n()) %>% arrange(desc(num_genes))
GetModules(wgcna.T.seurat) %>% mutate(isCandidate=ifelse(gene_name %in% SMR_signif_genes, 1, 0)) %>% group_by(module) %>% summarise(cnt=sum(isCandidate)) %>% arrange(desc(cnt))

wgcna.T.seurat$module_turquoise <- GetMEs(wgcna.T.seurat) %>% pull(turquoise) %>% as.numeric()
FeaturePlot(wgcna.T.seurat, features="module_turquoise", reduction="umap_celltype", pt.size=0.2) +
  scale_color_viridis_c(option="turbo") + umap_theme()

saveRDS(wgcna.T.seurat,
        "results/METAL/UKB_EURHGG_FinnGen_23andMe/hdWGCNA/wgcna.T.seurat_pt1.rds")






skin.seuratObj.KER.filtered <- readRDS("codes/scDRS/240929_celltype_reannot/KER_annotated_object_240929.rds")

DefaultAssay(skin.seuratObj.KER.filtered) <- "RNA"
skin.seuratObj.KER.filtered <- NormalizeData(skin.seuratObj.KER.filtered)

wgcna.KER.seurat2 <- SetupForWGCNA(
  skin.seuratObj.KER.filtered,
  gene_select = "custom",
  features=rownames(skin.seuratObj.KER.filtered),
  wgcna_name = "Ker2_hdWGCNA"
)

wgcna.KER.seurat2 <- MetacellsByGroups(
  seurat_obj = wgcna.KER.seurat2,
  group.by = c("Celltype2"),
  reduction = 'harmony',
  k = 25,
  max_shared = 10,
  ident.group = 'Celltype2'
)

wgcna.KER.seurat2 <- NormalizeMetacells(wgcna.KER.seurat2)

wgcna.KER.seurat2 <- SetDatExpr(
  wgcna.KER.seurat2,
  group_name = "Keratinocyte",
  group.by='Celltype2',
  assay = 'RNA',
  layer = 'data'
)

wgcna.KER.seurat2 <- TestSoftPowers(
  wgcna.KER.seurat2,
  networkType = 'signed'
)
plot_list <- PlotSoftPowers(wgcna.KER.seurat2)
wrap_plots(plot_list, ncol=2)

wgcna.KER.seurat2 <- ConstructNetwork(
  wgcna.KER.seurat2,
  tom_name = 'Keratinocyte',
  overwrite_tom = TRUE
)
PlotDendrogram(wgcna.KER.seurat2, main='Keratinocyte hdWGCNA Dendrogram')

wgcna.KER.seurat2 <- ModuleEigengenes(
 wgcna.KER.seurat2,
 verbose=F
)

GetModules(wgcna.KER.seurat2) %>% mutate(isCandidate=ifelse(gene_name %in% SMR_signif_genes, 1, 0)) %>% group_by(module) %>% summarise(cnt=sum(isCandidate)) %>% arrange(desc(cnt))

wgcna.KER.seurat2$module_grey <- GetMEs(wgcna.KER.seurat2) %>% pull(grey) %>% as.numeric()
FeaturePlot(wgcna.KER.seurat2, features="module_grey", reduction="umap_celltype", pt.size=0.2) +
  scale_color_viridis_c(option="turbo") + umap_theme()

saveRDS(wgcna.KER.seurat2,
        "results/METAL/UKB_EURHGG_FinnGen_23andMe/hdWGCNA/wgcna.KER.seurat_app2_pt1.rds")
