library(Seurat)
library(data.table)
library(dplyr)
library(ggplot2)
library(reshape2)


skin.seuratObj.all.filtered$tissuetype_bin <- ifelse(skin.seuratObj.all.filtered$tissuetype == "PP", "Disease", "Normal")

observed_counts <- table(skin.seuratObj.all.filtered$Annotation3, skin.seuratObj.all.filtered$tissuetype_bin)
total_counts <- margin.table(observed_counts, 1)
tissue_distribution <- margin.table(observed_counts, 2)
expected_counts <- outer(total_counts, tissue_distribution) / sum(observed_counts)
roe_values <- observed_counts / expected_counts


set.seed(42)
n_perm <- 10000

cell_types <- as.character(skin.seuratObj.all.filtered$Annotation3)
tissue_bin <- as.character(skin.seuratObj.all.filtered$tissuetype_bin)
all_celltypes <- rownames(observed_counts)
all_tissues <- colnames(observed_counts)
observed_roe <- as.matrix(observed_counts / expected_counts)

perm_roe_array <- array(NA_real_, dim = c(length(all_celltypes), length(all_tissues), n_perm),
                        dimnames = list(all_celltypes, all_tissues, NULL))
for (i in seq_len(n_perm)) {
  shuffled_tissue <- sample(tissue_bin)
  perm_obs <- table(factor(cell_types, levels = all_celltypes), factor(shuffled_tissue, levels = all_tissues))
  perm_exp <- outer(margin.table(perm_obs, 1), margin.table(perm_obs, 2)) / sum(perm_obs)
  perm_roe_array[, , i] <- as.matrix(perm_obs / perm_exp)
}

obs_dev <- abs(observed_roe - 1)
perm_dev <- abs(perm_roe_array - 1)
p_matrix <- matrix(NA_real_, nrow = nrow(observed_roe), ncol = ncol(observed_roe), dimnames = dimnames(observed_roe))
for (r in seq_len(nrow(observed_roe))) {
  for (c in seq_len(ncol(observed_roe))) {
    p_matrix[r, c] <- (sum(perm_dev[r, c, ] >= obs_dev[r, c]) + 1) / (n_perm + 1)
  }
}
fdr_matrix <- matrix(p.adjust(as.vector(p_matrix), method = "BH"), nrow = nrow(p_matrix), ncol = ncol(p_matrix), dimnames = dimnames(p_matrix))

roe_stat_df <- data.frame(
  cell_type = rep(rownames(observed_roe), times = ncol(observed_roe)),
  tissue = rep(colnames(observed_roe), each = nrow(observed_roe)),
  Roe = as.vector(observed_roe),
  p_value = as.vector(p_matrix),
  FDR = as.vector(fdr_matrix),
  stringsAsFactors = FALSE
)


roe_values <- as.matrix(roe_values)
roe_values_df <- data.frame(cell_type=rownames(roe_values), Disease=roe_values[,1], Normal=roe_values[,2])
roe_values_df$signed_Roe <- ifelse(roe_values_df$Disease > roe_values_df$Normal, roe_values_df$Disease, -1*roe_values_df$Normal)
rownames(roe_values_df) <- NULL
roe_values_df$major_celltype <- unlist(lapply(roe_values_df$cell_type, function(x) strsplit(x, "_")[[1]][1]))
roe_values_df$cluster <- unlist(lapply(roe_values_df$cell_type, function(x) strsplit(x, "_")[[1]][2]))

roe_values_df$FDR <- mapply(function(ct, signed) {
  tissue_used <- ifelse(signed > 0, "Disease", "Normal")
  roe_stat_df$FDR[roe_stat_df$cell_type == ct & roe_stat_df$tissue == tissue_used]
}, roe_values_df$cell_type, roe_values_df$signed_Roe)
roe_values_df$sig_label <- ifelse(roe_values_df$FDR < 0.05, "*", "")

p_Roe <- ggplot(roe_values_df, aes(x=cell_type, y=signed_Roe)) +
  geom_vline(xintercept=c(6.5, 11.5,17.5,22.5,26.5,32.5,41.5,44.5,47.5), linetype="dashed", color="grey80", size=.3) +
  geom_hline(yintercept=0.0, size=3) +
  geom_segment(aes(x=cell_type, xend=cell_type, y=0, yend=signed_Roe)) +
  geom_point(aes(fill=major_celltype), pch=21, size=10, color="black") +
  geom_text(aes(label=cluster), size=6, color="white") +
  geom_text(aes(y=ifelse(sign(signed_Roe)==1, signed_Roe + sign(signed_Roe)*0.30, signed_Roe + sign(signed_Roe)*0.40), label=sig_label),
            size=7, color="black", fontface="bold") +
  scale_fill_manual(values=cell_type_colors_3) +
  ggpubr::theme_pubclean(base_size = 14) +
  theme(axis.text.x=element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size=16),
        axis.text.y = element_text(size=16),
        legend.position = 'none')

pdf("Main_figs/Fig4D_Roe_with_perm.pdf", width=18, height=4)
p_Roe
dev.off()

roe_stat_export <- roe_stat_df %>%
  group_by(cell_type) %>%
  slice_max(Roe, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  dplyr::rename(enriched = tissue) %>%
  arrange(cell_type)

fwrite(roe_stat_export, "Supp_tables/Supp_Table_Fig4D_Roe_results_with_perm.tsv", sep="\t")






scDRS.res.df1.all <- fread("data/scDRS/scRNA_NatComm2023_prep5_reannotated_all_241208/PSORIASIS_group_seurat_clusters_statstics_prep5_all_RNAassay_241208.csv", sep=",", data.table=F)
scDRS.res.df.major <- fread("data/scDRS/scRNA_NatComm2023_prep5_reannotated_all_241208/PSORIASIS_group_major_celltype_statstics_prep5_all_RNAassay_241208.csv", sep=",", data.table=F)

scDRS.res.df1.all <- scDRS.res.df1.all %>% filter(n_cell >= 10)

scDRS.res.df1.all$prop.fdr010 <- (scDRS.res.df1.all$n_fdr_0.1 / scDRS.res.df1.all$n_cell) * 100
scDRS.res.df1.all$prop.fdr005 <- (scDRS.res.df1.all$n_fdr_0.05 / scDRS.res.df1.all$n_cell) * 100
scDRS.res.df.major$prop.fdr010 <- (scDRS.res.df.major$n_fdr_0.1 / scDRS.res.df.major$n_cell) * 100
scDRS.res.df.major$prop.fdr005 <- (scDRS.res.df.major$n_fdr_0.05 / scDRS.res.df.major$n_cell) * 100

scDRS.res.df1.all$celltype <- scDRS.res.df1.all$group
scDRS.res.df1.all$major_celltype <- sub("\\_c[0-9].*", "", scDRS.res.df1.all$group)
scDRS.res.df.major$celltype <- scDRS.res.df.major$group
scDRS.res.df.major$major_celltype <- sub("\\_c[0-9].*", "", scDRS.res.df.major$group)

tmp.celltypes <- unique(scDRS.res.df1.all$major_celltype)
scDRS.res.df1.all$major_celltype <- factor(scDRS.res.df1.all$major_celltype, levels=tmp.celltypes)
scDRS.res.df1.all$subgroup <- gsub('\\D+','', scDRS.res.df1.all$group)
scDRS.res.df.major$major_celltype <- factor(scDRS.res.df.major$major_celltype, levels=tmp.celltypes)
scDRS.res.df.major$subgroup <- gsub('\\D+','', scDRS.res.df.major$group)

scDRS.res.df1.all$assoc_fdr <- p.adjust(scDRS.res.df1.all$assoc_mcp, method="BH")
scDRS.res.df1.all$log10P <- -1*log10(scDRS.res.df1.all$assoc_mcp)
scDRS.res.df1.all$log10FDR <- -1*log10(scDRS.res.df1.all$assoc_fdr)
scDRS.res.df1.all$celltype <- factor(scDRS.res.df1.all$celltype, levels=scDRS.res.df1.all$celltype)
scDRS.res.df1.all$cluster <- unlist(lapply(scDRS.res.df1.all$celltype, function(x) strsplit(as.character(x), "_")[[1]][2]))
scDRS.res.df1.all$hetero_fdr <- p.adjust(scDRS.res.df1.all$hetero_mcp, method="BH")
scDRS.res.df1.all$log10hetero <- -1*log10(scDRS.res.df1.all$hetero_mcp)
scDRS.res.df1.all$log10hetero_fdr <- -1*log10(scDRS.res.df1.all$hetero_fdr)

scDRS.res.df.cells <- fread("data/scDRS/scRNA_NatComm2023_prep5_reannotated_all_241208/PSORIASIS_scDRS_result_prep5_all_RNAassay_241208_allcell.csv", sep=",", data.table=F)
scDRS.res.df.cells <- scDRS.res.df.cells %>% tibble::column_to_rownames("cellidx")






polar_bar_plot_HB <- function(df, tissue, breaks=c(1.0, 2.0, 3.0, 4.0), fdr.threshold=0.10,
                              fig_y_min=-6, inside_offset=-2, inside_scale=20) {
    df$cluster_text <- ifelse(df$assoc_fdr<fdr.threshold, df$cluster, "")
    df$signif_celltype <- ifelse(df$assoc_fdr<fdr.threshold, TRUE, FALSE)
    df$signifhetero_celltype <- ifelse(df$hetero_fdr<0.05, TRUE, FALSE)

    data_length = nrow(df)
    df$prop.fdr010 <- df$prop.fdr010 / inside_scale

    base_data <- df %>%
      group_by(major_celltype) %>%
      summarize(start=min(as.numeric(celltype)), end=max(as.numeric(celltype))) %>%
      rowwise() %>%
      mutate(title=mean(c(start, end)))

    geom_inside_rect <- geom_rect(data=df, aes(xmin = as.numeric(celltype) - 0.35,
                                                xmax = as.numeric(celltype) + 0.35,
                                                ymin=inside_offset,
                                               ymax=-log10hetero_fdr+inside_offset,
                                               fill=major_celltype, color=signifhetero_celltype,
                                               alpha=signifhetero_celltype))
    geom_outside_label <- geom_text(data=df, aes(x=as.numeric(celltype), y=log10FDR+1, label=cluster_text), color="black",
                              size=3, inherit.aes = F)

    p_combined <- ggplot(df) +
      geom_segment(
        data=data.frame(y=rep(0, data_length), yend=rep(inside_offset, data_length), x=as.numeric(df$celltype)),
        aes(x=x, xend=x, y=y, yend=yend), color="black", inherit.aes = F, linetype="dotted", width=.1) +
      geom_segment(
        data=data.frame(y=c(0, breaks), xend=rep(data_length, length(breaks)+1)),
        aes(x=0, xend=xend, y=y, yend=y), color="lightgrey", inherit.aes = F) +
      geom_segment(
        data=data.frame(y=-c(0, breaks)+inside_offset, xend=rep(data_length, length(breaks)+1)),
        aes(x=0, xend=xend, y=y, yend=y), color="lightgrey", inherit.aes = F) +
      geom_rect(data=df, aes(xmin = as.numeric(celltype) - 0.35,
                    xmax = as.numeric(celltype) + 0.35,
                    ymin = 0, ymax = log10FDR,
                    fill=major_celltype, color=signif_celltype, alpha=signif_celltype),
                stat = "identity") +
      scale_color_manual(values=c(NA, "black"), guide=FALSE)+
      scale_fill_manual(values=cell_type_colors_3) +
      geom_inside_rect + geom_outside_label +
      coord_polar() + theme_minimal(base_size = 12) + ylim(c(fig_y_min + inside_offset, 5)) + xlim(c(min(base_data$start), max(base_data$end)))

    for (tmpInBREAK in breaks) {
        p_combined <- p_combined + annotate(x = data_length*4/3 + 2, y = -tmpInBREAK + inside_offset,
            label = round(tmpInBREAK, 1), geom = "text", color = "black", size=3.5)
    }
    for (tmpOutBREAK in breaks) {
      p_combined <- p_combined + annotate(x = data_length*4/3 + 2, y = tmpOutBREAK,
            label = round(tmpOutBREAK, 1), geom = "text", color = "black", size=3.5)
    }

    p_combined <- p_combined +
            theme(
            text = element_text(color = "black"),
            axis.text = element_text(color="black"),
            panel.background = element_rect(fill = "white", color = "white"),
            panel.grid = element_blank(),
            panel.grid.major.x = element_blank(),
            axis.text.y = element_blank(),
            axis.title = element_blank(),
            axis.ticks = element_blank()
          ) + scale_x_discrete(labels=NULL) +
          geom_segment(data=base_data, aes(x = start-0.1, y = -1., xend = end+0.1, yend = -1.),
                       color=cell_type_colors_3[as.character(base_data$"major_celltype")], alpha=1, size=3., inherit.aes = FALSE)

    return(p_combined)
}

pdf("Manuscript/Main_fig/Fig3X_scDRS_subtypes.pdf", width=7, height=6)
polar_bar_plot_HB(scDRS.res.df1.all, tissue="all")
dev.off()






gg_color_hue <- function(n) {
  hues = seq(15, 375, length = n + 1)
  hcl(h = hues, l = 65, c = 100)[1:n]
}
rdgreybu_r <- rev(colorRampPalette(c("#FF3333", "#DDDDDD", "#3333FF"))(20))


skin.seuratObj.KER.filtered@meta.data <- merge(skin.seuratObj.KER.filtered@meta.data,
                                               scDRS.res.df.cells %>% select(raw_score, mc_pval), by=0, all.x=TRUE)
rownames(skin.seuratObj.KER.filtered@meta.data) <- skin.seuratObj.KER.filtered@meta.data$Row.names
skin.seuratObj.KER.filtered$scdrs_z <- as.numeric(scale(skin.seuratObj.KER.filtered$raw_score))
skin.seuratObj.KER.filtered$mc_pval_fdr <- p.adjust(skin.seuratObj.KER.filtered$mc_pval, method="BH")
skin.seuratObj.KER.filtered$mc_pval_fdr_signif <- factor(ifelse(skin.seuratObj.KER.filtered$mc_pval_fdr < 0.10, 1, 0))

pdf("Manuscript/Main_fig/Fig3X_KET_signif_scDRS.pdf", width=6, height=3.5)
ggplot(skin.seuratObj.KER.filtered@meta.data %>% arrange(mc_pval_fdr_signif),
       aes(x=umap_keratinocyte_1, y=umap_keratinocyte_2)) +
    geom_point(aes(color=mc_pval_fdr_signif), size=1, alpha=.5) +
    geom_density_2d(data=skin.seuratObj.KER.filtered@meta.data %>% filter(mc_pval_fdr_signif==1), size=.25, color="darkblue", alpha=.5, geom="polygon",
                    adjust=.5, show.legend=F) +
    labs(x="UMAP_1", y="UMAP_2", color="significant scDRS")+
    theme_classic(base_size=14) +
    scale_color_manual(values=c("#BBBBBB", "red"), labels = c("No", "Yes")) + NoAxes() + theme(aspect.ratio = 1)
dev.off()






skin.seuratObj.MYE.prep <- readRDS("codes/scDRS/240929_celltype_reannot/myeloid_annotated_object_240929.rds")
skin.seuratObj.MYE.prep$annotation_myeloid <- gsub("Myeloid", "MYE", skin.seuratObj.MYE.prep$annotation_myeloid)
skin.seuratObj.MYE.prep@meta.data <- merge(skin.seuratObj.MYE.prep@meta.data,
                                               scDRS.res.df.cells %>% select(raw_score, mc_pval), by=0, all.x=TRUE)
rownames(skin.seuratObj.MYE.prep@meta.data) <- skin.seuratObj.MYE.prep@meta.data$Row.names
skin.seuratObj.MYE.prep$scdrs_z <- as.numeric(scale(skin.seuratObj.MYE.prep$raw_score))

p_mye_scdrs <- FeaturePlot(skin.seuratObj.MYE.prep, "scdrs_z", pt.size=.25) + scale_color_gradientn(colours = rdgreybu_r)
p_mye_scdrs[[1]]$data <- p_mye_scdrs[[1]]$data %>% arrange(abs(scdrs_z))
p_mye_scdrs[[1]]$layers[[2]] <- p_mye_scdrs[[1]]$layers[[1]]
p_mye_scdrs[[1]]$layers[[2]]$aes_params$alpha <- 1

pdf("Manuscript/Main_fig/Fig3X_myeloid_scDRS.pdf", width=10, height=4)
p_mye_scdrs[[1]] + NoAxes() + ggtitle("") + labs(color="scDRS (z-score)")
dev.off()






skin.seuratObj.T.prep <- readRDS("data/scDRS/240929_celltype_reannot/Tcell_annotated_object_240929.rds")
skin.seuratObj.T.prep$annotation_T <- gsub("T_cell", "T", skin.seuratObj.T.prep$annotation_T)
skin.seuratObj.T.prep@meta.data <- merge(skin.seuratObj.T.prep@meta.data,
                                               scDRS.res.df.cells %>% select(raw_score, mc_pval), by=0, all.x=TRUE)
rownames(skin.seuratObj.T.prep@meta.data) <- skin.seuratObj.T.prep@meta.data$Row.names
skin.seuratObj.T.prep$scdrs_z <- as.numeric(scale(skin.seuratObj.T.prep$raw_score))

p_T_scdrs <- FeaturePlot(skin.seuratObj.T.prep, "scdrs_z", pt.size=.25) + scale_color_gradientn(colours = rdgreybu_r)
p_T_scdrs[[1]]$data <- p_T_scdrs[[1]]$data %>% arrange(abs(scdrs_z))
p_T_scdrs[[1]] <- p_T_scdrs[[1]] + scale_color_gradientn(colours=rdgreybu_r,
                                                         limits=c(-max(abs(p_T_scdrs[[1]]$data$scdrs_z)), max(abs(p_T_scdrs[[1]]$data$scdrs_z))))
p_T_scdrs[[1]]$layers[[2]] <- p_T_scdrs[[1]]$layers[[1]]
p_T_scdrs[[1]]$layers[[2]]$aes_params$alpha <- 1

pdf("Manuscript/Main_fig/Fig3X_T_scDRS.pdf", width=10, height=4)
p_T_scdrs[[1]] + NoAxes() + ggtitle("") + labs(color="scDRS (z-score)")
dev.off()
