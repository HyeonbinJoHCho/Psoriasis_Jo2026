library(data.table)
library(dplyr)
library(ggpubr)


PRS.METAL_to_UKB_df <- fread("PRScs_out/FinnGenEURHGG_to_UKB_PRScs.profile", sep=" ", data.table=F)

ukb.metadata.df <- fread("data/Psoriasis/UKB_phenotype/GWAS_approach4_all_samples_add_selfReport_240301.tsv", sep="\t", data.table=F)
ukb.metadata.df <- ukb.metadata.df[!duplicated(ukb.metadata.df),]

temp_PSO_case_df <- fread("data/UKB_PSO_diagnosed_info_notfiltered.tsv", sep="\t", data.table=F)

ukb.metadata.df.merged <- left_join(ukb.metadata.df, temp_PSO_case_df %>% dplyr::select(subjectID, PSO_case) %>%
                                                              dplyr::rename(IID=subjectID, PSO_ICD=PSO_case),
                                    by="IID")
ukb.metadata.df.merged <- ukb.metadata.df.merged[!duplicated(ukb.metadata.df.merged$IID),]
ukb.metadata.df.merged$PSO_self_report_only = ifelse(ukb.metadata.df.merged$PSO_case==1, 0,
                                                     ifelse(ukb.metadata.df.merged$PSO_self_report==1, 1, 0))

PRS.METAL_to_UKB_df <- left_join(PRS.METAL_to_UKB_df, ukb.metadata.df.merged %>% dplyr::select(IID, PSO_case_all, PSO_self_report, PSO_ICD, PSO_self_report_only, age, sex, BMI, PC1, PC2, PC3, PC4, PC5, PC6, PC7, PC8, PC9, PC10),
                             by=c("IID"))
PRS.METAL_to_UKB_df$PSO_category <- ifelse(
  PRS.METAL_to_UKB_df$PSO_ICD == 1, "ICD_diagnosis",
  ifelse(PRS.METAL_to_UKB_df$PSO_self_report_only == 1, "self_reported_only",
         "Control"
  )
)
PRS.METAL_to_UKB_df$PSO_category <- factor(PRS.METAL_to_UKB_df$PSO_category, levels=c("Control", "self_reported_only", "ICD_diagnosis"))






vars <- c("SCORE", paste0("PC", 1:10), "age", "sex", "BMI")
df_sub <- PRS.METAL_to_UKB_df[, vars]

df_complete <- na.omit(df_sub)

formula_str <- paste("SCORE ~", paste(vars[-1], collapse = " + "))
model <- lm(as.formula(formula_str), data = df_complete)

residuals_vec <- residuals(model)

PRS.METAL_to_UKB_df$adj_PRS <- NA
PRS.METAL_to_UKB_df$adj_PRS[as.numeric(rownames(df_complete))] <- residuals_vec

PRS.METAL_to_UKB_df$adj_PRS <- scale(PRS.METAL_to_UKB_df$adj_PRS)






my_comparisons <- list(
  c("Control", "self_reported_only"),
  c("self_reported_only", "ICD_diagnosis"),
  c("Control", "ICD_diagnosis")
)

pdf(file="Supp_figs/Fig_XX_revision3_EURHGGFinnGen_to_UKB_stratified_PRS.pdf", width=7, height=4)
ggboxplot(
  PRS.METAL_to_UKB_df,
  x = "PSO_category",
  y = "adj_PRS",
  fill = "PSO_category",
  outlier.shape = NA,
  width = 0.5,
  palette = c("#deebf7", "#9ecae1", "#3182bd")
) +
  stat_compare_means(comparisons = my_comparisons, method = "t.test") +
  ylab("Standardized PRS") +

  stat_summary(
    fun = median,
    geom = "text",
    aes(label = sprintf("%.2f", ..y..)),
    vjust = -0.0,
    position = position_nudge(x = 0.40),
    size = 5,
    color = "black"
  )

dev.off()
