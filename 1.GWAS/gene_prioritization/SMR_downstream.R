library(data.table)
library(dplyr)


candidate.gene.df <- fread("results/METAL/UKB_EURHGG_FinnGen_23andMe/GenePrioritization/all_interested_genes_meeting_minimum_criteria.tsv", sep="\t", data.table=F)


smr.res.skin1.df <- fread("results/METAL/UKB_EURHGG_FinnGen_23andMe/SMR/GTEX_skinSun_smr.smr", sep="\t", data.table=F)
smr.res.skin2.df <- fread("results/METAL/UKB_EURHGG_FinnGen_23andMe/SMR/GTEX_skinNosun_smr.smr", sep="\t", data.table=F)
smr.res.wholeblood.df <- fread("results/METAL/UKB_EURHGG_FinnGen_23andMe/SMR/GTEX_wholeblood_smr.smr", sep="\t", data.table=F)






smr.skin1.filtered <- smr.res.skin1.df %>% filter(Gene %in% candidate.gene.df$gene)
smr.skin2.filtered <- smr.res.skin2.df %>% filter(Gene %in% candidate.gene.df$gene)
smr.wholeblood.filtered <- smr.res.wholeblood.df %>% filter(Gene %in% candidate.gene.df$gene)

smr.skin1.filtered %>% filter(p_SMR < 0.05 & p_HEIDI > 0.05) %>% dplyr::select(Gene, topSNP, b_SMR, se_SMR, p_SMR, p_HEIDI) %>% arrange(p_SMR)
smr.skin2.filtered %>% filter(p_SMR < 0.05 & p_HEIDI > 0.05) %>% dplyr::select(Gene, topSNP, b_SMR, se_SMR, p_SMR, p_HEIDI) %>% arrange(p_SMR)
smr.wholeblood.filtered %>% filter(p_SMR < 0.05 & p_HEIDI > 0.05) %>% dplyr::select(Gene, topSNP, b_SMR, se_SMR, p_SMR, p_HEIDI) %>% arrange(p_SMR)






smr.skin1.filtered$bonferroni_SMR <- p.adjust(smr.skin1.filtered$p_SMR)
smr.skin2.filtered$bonferroni_SMR <- p.adjust(smr.skin2.filtered$p_SMR)
smr.wholeblood.filtered$bonferroni_SMR <- p.adjust(smr.wholeblood.filtered$p_SMR)

skin_sun_final <- smr.skin1.filtered %>% filter(bonferroni_SMR < 0.05) %>% dplyr::select(Gene, topSNP, b_SMR, se_SMR, p_SMR, p_HEIDI) %>% arrange(p_SMR)
skin_nosun_final <- smr.skin2.filtered %>% filter(bonferroni_SMR < 0.05) %>% dplyr::select(Gene, topSNP, b_SMR, se_SMR, p_SMR, p_HEIDI) %>% arrange(p_SMR)
wholeblood_final <- smr.wholeblood.filtered %>% filter(bonferroni_SMR < 0.05) %>% dplyr::select(Gene, topSNP, b_SMR, se_SMR, p_SMR, p_HEIDI) %>% arrange(p_SMR)

skin_sun_final$HEIDI_test <- ifelse(skin_sun_final$p_HEIDI < 0.05, "X", "")
skin_nosun_final$HEIDI_test <- ifelse(skin_nosun_final$p_HEIDI < 0.05, "X", "")
wholeblood_final$HEIDI_test <- ifelse(wholeblood_final$p_HEIDI < 0.05, "X", "")






SMR_final <- full_join(
                        full_join(skin_sun_final %>% filter(HEIDI_test != "X") %>%
                                     mutate(SMR_skin1=ifelse(b_SMR>0., 2, 1)) %>% select(Gene, SMR_skin1),

                                 skin_nosun_final %>% filter(HEIDI_test != "X")  %>%
                                     mutate(SMR_skin2=ifelse(b_SMR>0., 2, 1)) %>% dplyr::select(Gene, SMR_skin2),
                                 by="Gene"),

                                  wholeblood_final %>% filter(HEIDI_test != "X") %>%
                                      mutate(SMR_wholeblood=ifelse(b_SMR>0., 2, 1)) %>% dplyr::select(Gene, SMR_wholeblood),
                                 by="Gene")

SMR_final <- SMR_final %>% filter(!grepl("HLA", Gene))
SMR_final <- SMR_final %>% filter(!grepl("MIC", Gene))
