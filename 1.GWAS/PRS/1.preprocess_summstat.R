
library(dplyr)
library(data.table)

psoriasis.23andMe.df.before.duffy <- fread("data/Psoriasis/psoriasis.23andme.df.filtered_original_240321.tsv.gz",
                                           sep="\t", data.table=F)
psoriasis.23andMe.df.before.duffy$P <- ifelse(psoriasis.23andMe.df.before.duffy$P < 1e-300, 1e-300,
                                              psoriasis.23andMe.df.before.duffy$P)


fwrite(psoriasis.23andMe.df.before.duffy %>%
         dplyr::filter((FRQ>0.01) & (FRQ<0.99)) %>%
         dplyr::select(SNP, ALT, REF, BETA, P) %>%
         dplyr::rename(A1=ALT, A2=REF),
       "data/Psoriasis/psoriasis.23andme.df.filtered_original_240321_PRScs_formatted_plim1e300.tsv.gz",
       sep="\t")




psoriasis.23andMe.df.after.duffy <- fread("data/Psoriasis/psoriasis.23andme.df.filtered_duffy_240321.tsv.gz",
                                           sep="\t", data.table=F)
psoriasis.23andMe.df.after.duffy$P <- ifelse(psoriasis.23andMe.df.after.duffy$P < 1e-300, 1e-300,
                                             psoriasis.23andMe.df.after.duffy$P)


fwrite(psoriasis.23andMe.df.after.duffy %>%
         dplyr::filter((FRQ>0.01) & (FRQ<0.99)) %>%
         dplyr::select(SNP, ALT, REF, BETA_DUFFY, P) %>%
         dplyr::rename(A1=ALT, A2=REF, BETA=BETA_DUFFY),
       "data/Psoriasis/psoriasis.23andme.df.filtered_duffy_240321_PRScs_formatted_plim1e300.tsv.gz",
       sep="\t")
