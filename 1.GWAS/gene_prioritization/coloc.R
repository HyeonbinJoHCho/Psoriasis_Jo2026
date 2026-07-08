library(data.table)
library(dplyr)
library(ggplot2)
library(qqman)
library(coloc)


METAL.df.prep <- fread("data/Psoriasis/METAL/UKB_EURHGG_FinnGen_23andMe/UKB_EURHGG_FinnGen_23andMe_merged_rsID_numericP_plim_1e300.tsv.gz",
                       sep="\t", data.table=F)

METAL.df.prep.indeploci <- fread("data/Psoriasis/METAL/UKB_EURHGG_FinnGen_23andMe/UKB_EURHGG_FinnGen_23andMe_merged_rsID.indeploci.COJO.tsv.gz", sep="\t", data.table=F)

METAL.df.prep.novelloci <- fread("data/Psoriasis/METAL/UKB_EURHGG_FinnGen_23andMe/UKB_EURHGG_FinnGen_23andMe_merged_rsID.novelloci.COJO.tsv.gz", sep="\t", data.table=F)






METAL.df.prep2 <- METAL.df.prep %>% mutate(SNP=ifelse(is.na(METAL.df.prep$SNP), paste0(METAL.df.prep$CHR, ":", METAL.df.prep$BP), METAL.df.prep$SNP)) %>%
    filter(!duplicated(SNP))

liftover_hg38_bed <- fread("data/Psoriasis/METAL/UKB_EURHGG_FinnGen_23andMe/UKB_EURHGG_FinnGen_23andMe_merged_rsID_prep2_GRCh38_liftover.bed", sep="\t", data.table=F)
colnames(liftover_hg38_bed) <- c("CHR", "BP_1", "BP", "SNP")

METAL.df.prep.GRCh38 <- liftover_hg38_bed %>% select("SNP", "CHR", "BP") %>% left_join(METAL.df.prep2 %>% select(-CHR, -BP), by="SNP")

indeploci.SNPs.hg19.df <- fread("data/Psoriasis/METAL/UKB_EURHGG_FinnGen_23andMe/UKB_EURHGG_FinnGen_23andMe_merged_rsID.indeploci.COJO.tsv.gz", sep="\t", data.table=F)

METAL.df.prep.GRCh38.indeploci.df <- METAL.df.prep.GRCh38[METAL.df.prep.GRCh38$SNP %in% indeploci.SNPs.hg19.df$SNP,]
rownames(METAL.df.prep.GRCh38.indeploci.df) <- NULL

METAL.df.prep.GRCh38.formatted <- METAL.df.prep.GRCh38 %>%
                                                        mutate(P=ifelse(P < 1e-300, 1e-300, P)) %>%
                                                          mutate(MarkerID_hg38=ifelse(ALT>REF,
                                                                                 paste0(CHR,":",BP,":",REF,":",ALT),
                                                                                 paste0(CHR,":",BP,":",ALT,":",REF)),
                                                                 type="cc",
                                                                 varbeta=SE**2,
                                                                 N = 1131685,
                                                                 MAF=ifelse(FRQ < 0.5, FRQ, 1-FRQ)) %>%
                                                          rename(beta=BETA, snp=MarkerID_hg38, chr=CHR,
                                                                 position=BP, tmp=SNP, pvalues=P) %>%
                                                          select(beta, varbeta, snp, chr, position, type, N, MAF, pvalues)






for (tmpCHR in seq(1, 22)) {
  print(tmpCHR)
  filepath <- paste0("refs/GTEx/v8/GTEx_v8_eQTL_all_formatted/", sprintf("GTEx_Analysis_v8_QTLs_GTEx_Analysis_v8_eQTL_all_associations_Whole_Blood.allpairs.chr%s.eqtl", tmpCHR))

  tmpdf <- fread(filepath, sep="\t", data.table=F)

  if (tmpCHR == 1) {
    eQTL.wholeblood.df <- tmpdf
  } else {
    eQTL.wholeblood.df <- rbind(tmpdf, eQTL.wholeblood.df)
  }
}

eQTL.wholeblood.df.formatted <- eQTL.wholeblood.df %>% rename(pvalues=`P-value`, position=pos, MAF=maf) %>%
                                                mutate(N=670, varbeta=se**2, type="quant") %>%
                                                select(beta, varbeta, snp, chr, position, type, N, MAF, pvalues, ProbeID)

coloc.res.df <- NULL
iter.idx <- 0
current.pph4.cnt <- 0
for (idx in 1:nrow(METAL.df.prep.GRCh38.indeploci.df)) {
  print(paste0("[", Sys.time(), "] ", sprintf("idx : %s", idx)))
  print(paste0("current pp.h4 > 0.9: ", current.pph4.cnt))

  tmpSNP <- METAL.df.prep.GRCh38.indeploci.df[idx, "SNP"]
  tmpCHR <- METAL.df.prep.GRCh38.indeploci.df[idx, "CHR"]
  tmpBP <- METAL.df.prep.GRCh38.indeploci.df[idx, "BP"]

  tmpPSO <- METAL.df.prep.GRCh38.formatted %>% subset((chr==tmpCHR) & (position > tmpBP-250000) & (position < tmpBP+250000))
  tmpPSO <- tmpPSO[!duplicated(tmpPSO$snp),]

  tmpEQTL <- eQTL.wholeblood.df.formatted %>% subset((chr==tmpCHR) & (position > tmpBP-250000) & (position < tmpBP+250000))

  unique.genes <- unique(tmpEQTL$ProbeID)

  for (tmpGENE in unique.genes) {
    iter.idx <- iter.idx + 1

    tmpEQTL.GENE <- tmpEQTL %>% subset(ProbeID == tmpGENE)

    suppressWarnings(
    my.res <- coloc.abf(dataset1=tmpPSO, dataset2=tmpEQTL.GENE)
    )

    my.res.summary <- my.res$summary
    my.res.summary$CHR <- tmpCHR
    my.res.summary$BP <- tmpBP
    my.res.summary$leadSNP <- tmpSNP
    my.res.summary$ProbeID <- tmpGENE

    if (iter.idx == 1) {
      coloc.res.df <- my.res.summary
    } else {
      coloc.res.df <- rbind(coloc.res.df, my.res.summary)
      if (my.res.summary$PP.H4.abf>0.9) {current.pph4.cnt <- current.pph4.cnt + 1 }
    }
  }
}

coloc.res.df2 <- coloc.res.df %>% data.frame() %>%
                                      mutate(nsnps=as.numeric(nsnps),
                                             PP.H0.abf=as.numeric(PP.H0.abf),
                                             PP.H1.abf=as.numeric(PP.H1.abf),
                                             PP.H2.abf=as.numeric(PP.H2.abf),
                                             PP.H3.abf=as.numeric(PP.H3.abf),
                                             PP.H4.abf=as.numeric(PP.H4.abf),
                                             CHR=as.integer(CHR),
                                             BP=as.integer(BP),
                                             leadSNP=as.character(leadSNP),
                                             ProbeID=as.character(ProbeID))
rownames(coloc.res.df2) <- NULL

fwrite(coloc.res.df2 %>% arrange(desc(PP.H4.abf)),
       "results/METAL/UKB_EURHGG_FinnGen_23andMe/coloc/COJO_indeploci_wholeblood_pm250kb_coloc.tsv",
       sep="\t")






for (tmpCHR in seq(1, 22)) {
  print(tmpCHR)
  filepath <- paste0("refs/GTEx/v8/GTEx_v8_eQTL_all_formatted/", sprintf("GTEx_Analysis_v8_QTLs_GTEx_Analysis_v8_eQTL_all_associations_Skin_Not_Sun_Exposed_Suprapubic.allpairs.chr%s.eqtl", tmpCHR))

  tmpdf <- fread(filepath, sep="\t", data.table=F)

  if (tmpCHR == 1) {
    eQTL.skinnotexposed.df <- tmpdf
  } else {
    eQTL.skinnotexposed.df <- rbind(tmpdf, eQTL.skinnotexposed.df)
  }
}

eQTL.skinnotexposed.df.formatted <- eQTL.skinnotexposed.df %>% rename(pvalues=`P-value`, position=pos, MAF=maf) %>%
                                                mutate(N=517, varbeta=se**2, type="quant") %>%
                                                select(beta, varbeta, snp, chr, position, type, N, MAF, pvalues, ProbeID)

skinnotexposed.coloc.res.df <- NULL
iter.idx <- 0
current.pph4.cnt <- 0
for (idx in 1:nrow(METAL.df.prep.GRCh38.indeploci.df)) {
  print(paste0("[", Sys.time(), "] ", sprintf("idx : %s", idx)))
  print(paste0("current pp.h4 > 0.9: ", current.pph4.cnt))

  tmpSNP <- METAL.df.prep.GRCh38.indeploci.df[idx, "SNP"]
  tmpCHR <- METAL.df.prep.GRCh38.indeploci.df[idx, "CHR"]
  tmpBP <- METAL.df.prep.GRCh38.indeploci.df[idx, "BP"]

  tmpPSO <- METAL.df.prep.GRCh38.formatted %>% subset((chr==tmpCHR) & (position > tmpBP-250000) & (position < tmpBP+250000))
  tmpPSO <- tmpPSO[!duplicated(tmpPSO$snp),]

  tmpEQTL <- eQTL.skinnotexposed.df.formatted %>% subset((chr==tmpCHR) & (position > tmpBP-250000) & (position < tmpBP+250000))

  unique.genes <- unique(tmpEQTL$ProbeID)

  for (tmpGENE in unique.genes) {
    iter.idx <- iter.idx + 1

    tmpEQTL.GENE <- tmpEQTL %>% subset(ProbeID == tmpGENE)

    if (length(intersect(tmpPSO$snp, tmpEQTL.GENE$snp))>=1) {

      my.res <- coloc.abf(dataset1=tmpPSO, dataset2=tmpEQTL.GENE)

      my.res.summary <- my.res$summary
      my.res.summary$CHR <- tmpCHR
      my.res.summary$BP <- tmpBP
      my.res.summary$leadSNP <- tmpSNP
      my.res.summary$ProbeID <- tmpGENE

      if (iter.idx == 1) {
        skinnotexposed.coloc.res.df <- my.res.summary
      } else {
        skinnotexposed.coloc.res.df <- rbind(skinnotexposed.coloc.res.df, my.res.summary)
        if (my.res.summary$PP.H4.abf>0.9) {current.pph4.cnt <- current.pph4.cnt + 1 }
      }

    } else {
      next
    }
  }
}

skinnotexposed.coloc.res.df2 <- skinnotexposed.coloc.res.df %>% data.frame() %>%
                                      mutate(nsnps=as.numeric(nsnps),
                                             PP.H0.abf=as.numeric(PP.H0.abf),
                                             PP.H1.abf=as.numeric(PP.H1.abf),
                                             PP.H2.abf=as.numeric(PP.H2.abf),
                                             PP.H3.abf=as.numeric(PP.H3.abf),
                                             PP.H4.abf=as.numeric(PP.H4.abf),
                                             CHR=as.integer(CHR),
                                             BP=as.integer(BP),
                                             leadSNP=as.character(leadSNP),
                                             ProbeID=as.character(ProbeID))
rownames(skinnotexposed.coloc.res.df2) <- NULL

fwrite(skinnotexposed.coloc.res.df2 %>% arrange(desc(PP.H4.abf)),
       "results/METAL/UKB_EURHGG_FinnGen_23andMe/coloc/COJO_indeploci_skinnotexposed_pm250kb_coloc.tsv",
       sep="\t")






eQTL.skinexposed.df <- NULL
for (tmpCHR in seq(1, 22)) {
  print(tmpCHR)
  filepath <- paste0("refs/GTEx/v8/GTEx_v8_eQTL_all_formatted/", sprintf("GTEx_Analysis_v8_QTLs_GTEx_Analysis_v8_eQTL_all_associations_Skin_Sun_Exposed_Lower_leg.allpairs.chr%s.eqtl", tmpCHR))

  tmpdf <- fread(filepath, sep="\t", data.table=F)

  if (tmpCHR == 1) {
    eQTL.skinexposed.df <- tmpdf
  } else {
    eQTL.skinexposed.df <- rbind(tmpdf, eQTL.skinexposed.df)
  }
}

eQTL.skinexposed.df.formatted <- eQTL.skinexposed.df %>% rename(pvalues=`P-value`, position=pos, MAF=maf) %>%
                                                mutate(N=605, varbeta=se**2, type="quant") %>%
                                                select(beta, varbeta, snp, chr, position, type, N, MAF, pvalues, ProbeID)

skinexposed.coloc.res.df <- NULL
iter.idx <- 0
current.pph4.cnt <- 0
for (idx in 1:nrow(METAL.df.prep.GRCh38.indeploci.df)) {
  print(paste0("[", Sys.time(), "] ", sprintf("idx : %s", idx)))
  print(paste0("current pp.h4 > 0.9: ", current.pph4.cnt))

  tmpSNP <- METAL.df.prep.GRCh38.indeploci.df[idx, "SNP"]
  tmpCHR <- METAL.df.prep.GRCh38.indeploci.df[idx, "CHR"]
  tmpBP <- METAL.df.prep.GRCh38.indeploci.df[idx, "BP"]

  tmpPSO <- METAL.df.prep.GRCh38.formatted %>% subset((chr==tmpCHR) & (position > tmpBP-250000) & (position < tmpBP+250000))
  tmpPSO <- tmpPSO[!duplicated(tmpPSO$snp),]

  tmpEQTL <- eQTL.skinexposed.df.formatted %>% subset((chr==tmpCHR) & (position > tmpBP-250000) & (position < tmpBP+250000))

  unique.genes <- unique(tmpEQTL$ProbeID)

  for (tmpGENE in unique.genes) {
    iter.idx <- iter.idx + 1

    tmpEQTL.GENE <- tmpEQTL %>% subset(ProbeID == tmpGENE)

    if (length(intersect(tmpPSO$snp, tmpEQTL.GENE$snp))>=1) {

      my.res <- coloc.abf(dataset1=tmpPSO, dataset2=tmpEQTL.GENE)

      my.res.summary <- my.res$summary
      my.res.summary$CHR <- tmpCHR
      my.res.summary$BP <- tmpBP
      my.res.summary$leadSNP <- tmpSNP
      my.res.summary$ProbeID <- tmpGENE

      if (iter.idx == 1) {
        skinexposed.coloc.res.df <- my.res.summary
      } else {
        skinexposed.coloc.res.df <- rbind(skinexposed.coloc.res.df, my.res.summary)
        if (my.res.summary$PP.H4.abf>0.9) {current.pph4.cnt <- current.pph4.cnt + 1 }
      }

    } else {
      next
    }
  }
}

skinexposed.coloc.res.df2 <- skinexposed.coloc.res.df %>% data.frame() %>%
                                      mutate(nsnps=as.numeric(nsnps),
                                             PP.H0.abf=as.numeric(PP.H0.abf),
                                             PP.H1.abf=as.numeric(PP.H1.abf),
                                             PP.H2.abf=as.numeric(PP.H2.abf),
                                             PP.H3.abf=as.numeric(PP.H3.abf),
                                             PP.H4.abf=as.numeric(PP.H4.abf),
                                             CHR=as.integer(CHR),
                                             BP=as.integer(BP),
                                             leadSNP=as.character(leadSNP),
                                             ProbeID=as.character(ProbeID))
rownames(skinexposed.coloc.res.df2) <- NULL

fwrite(skinexposed.coloc.res.df2 %>% arrange(desc(PP.H4.abf)),
       "results/METAL/UKB_EURHGG_FinnGen_23andMe/coloc/COJO_indeploci_skinexposed_pm250kb_coloc.tsv",
       sep="\t")






eQTLgen.df <- fread("refs/eQTLGen/cis_full/2019-12-11-cis-eQTLsFDR-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz",
                    sep="\t", data.table=F)

eQTLgen.maf.df <- fread("refs/eQTLGen/cis_full/2018-07-18_SNP_AF_for_AlleleB_combined_allele_counts_and_MAF_pos_added.txt.gz", sep='\t', data.table=F)

eQTLgen.df.filtered <- eQTLgen.df %>% select(SNP, Zscore, GeneSymbol, Pvalue, NrSamples)
eQTLgen.df.filtered <- eQTLgen.df.filtered %>% data.frame() %>% left_join(eQTLgen.maf.df %>% select(SNP, hg19_chr, hg19_pos, AlleleB_all), by="SNP")

eQTLgen.df.filtered <- eQTLgen.df.filtered %>% mutate(beta= (Zscore / sqrt((2*AlleleB_all)*(1-AlleleB_all)*(NrSamples + Zscore**2))),
                                                      se = (1 / sqrt((2*AlleleB_all)*(1-AlleleB_all)*(NrSamples + Zscore**2))))

eQTLgen.df.formatted <- eQTLgen.df.filtered %>% rename(pvalues=Pvalue, chr=hg19_chr, position=hg19_pos, MAF=AlleleB_all, N=NrSamples, snp=SNP) %>%
                                        mutate(beta) %>%
                                                mutate(varbeta=se**2, type="quant") %>%
                                                select(beta, varbeta, snp, chr, position, type, N, MAF, pvalues, GeneSymbol)

eQTLgen.df.formatted <- eQTLgen.df.formatted %>% mutate(MAF=ifelse(MAF>0.5, 1-MAF, MAF))
eQTLgen.df.formatted <- eQTLgen.df.formatted %>% arrange(chr, position)

METAL.df.foreQTLGen.formatted <- METAL.df.prep %>%
                                                rename(beta=BETA, pvalues=P, chr=CHR, position=BP, MAF=FRQ, snp=SNP) %>%
                                                mutate(varbeta=SE**2, type="cc") %>%
                                                mutate(MAF=ifelse(MAF < 0.5, MAF, 1-MAF)) %>%
                                                select(beta, varbeta, snp, chr, position, type, N, MAF, pvalues)

METAL.df.foreQTLGen.formatted <- METAL.df.foreQTLGen.formatted %>% tidyr::separate(col="snp",sep=",", into="snp")

eqtlgen.coloc.res.df <- NULL
iter.idx <- 0
current.pph4.cnt.080 <- 0
current.pph4.cnt.095 <- 0
for (idx in 1:nrow(METAL.df.prep.indeploci)) {
  print(paste0("[", Sys.time(), "] ", sprintf("idx : %s", idx)))
  print(paste0("current pp.h4 > 0.80: ", current.pph4.cnt.080))
  print(paste0("current pp.h4 > 0.95: ", current.pph4.cnt.095))

  tmpSNP <- METAL.df.prep.indeploci[idx, "SNP"]
  tmpCHR <- METAL.df.prep.indeploci[idx, "CHR"]
  tmpBP <- METAL.df.prep.indeploci[idx, "BP"]

  tmpPSO <- METAL.df.foreQTLGen.formatted %>% subset((chr==tmpCHR) & (position > (tmpBP-250000)) & (position < (tmpBP+250000)))
  tmpPSO <- tmpPSO[!duplicated(tmpPSO$snp),]

  tmpEQTL <- eQTLgen.df.formatted %>% subset((chr==tmpCHR) & (position > (tmpBP-250000)) & (position < (tmpBP+250000)))

  unique.genes <- unique(tmpEQTL$GeneSymbol)

  for (tmpGENE in unique.genes) {
    iter.idx <- iter.idx + 1

    tmpEQTL.GENE <- tmpEQTL %>% subset(GeneSymbol == tmpGENE)
    tmpEQTL.GENE <- tmpEQTL.GENE[!duplicated(tmpEQTL.GENE$snp),]

    if (length(intersect(tmpPSO$snp, tmpEQTL.GENE$snp))>=1) {

        my.res <- coloc.abf(dataset1=tmpPSO, dataset2=tmpEQTL.GENE)

        my.res.summary <- my.res$summary
        my.res.summary$CHR <- tmpCHR
        my.res.summary$BP <- tmpBP
        my.res.summary$leadSNP <- tmpSNP
        my.res.summary$GeneSymbol <- tmpGENE

        if (iter.idx == 1) {
          eqtlgen.coloc.res.df <- my.res.summary
        } else {
          eqtlgen.coloc.res.df <- rbind(eqtlgen.coloc.res.df, my.res.summary)
          if (my.res.summary$PP.H4.abf>0.95) {current.pph4.cnt.095 <- current.pph4.cnt.095 + 1 }
          if (my.res.summary$PP.H4.abf>0.8) {current.pph4.cnt.080 <- current.pph4.cnt.080 + 1 }
        }
    }
  }
}

eqtlgen.coloc.res.df2 <- eqtlgen.coloc.res.df %>% data.frame() %>%
                                      mutate(nsnps=as.numeric(nsnps),
                                             PP.H0.abf=as.numeric(PP.H0.abf),
                                             PP.H1.abf=as.numeric(PP.H1.abf),
                                             PP.H2.abf=as.numeric(PP.H2.abf),
                                             PP.H3.abf=as.numeric(PP.H3.abf),
                                             PP.H4.abf=as.numeric(PP.H4.abf),
                                             CHR=as.integer(CHR),
                                             BP=as.integer(BP),
                                             leadSNP=as.character(leadSNP),
                                             GeneSymbol=as.character(GeneSymbol))
rownames(eqtlgen.coloc.res.df2) <- NULL

fwrite(eqtlgen.coloc.res.df2 %>% arrange(desc(PP.H4.abf)),
       "results/METAL/UKB_EURHGG_FinnGen_23andMe/coloc/COJO_indeploci_eqtlGEN_pm250kb_coloc.tsv",
       sep="\t")
