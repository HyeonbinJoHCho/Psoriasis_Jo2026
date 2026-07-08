library(data.table)
library(dplyr)


python_path <- "/data1/hyunbin/antihyp_psoriasis/conda_envs/ldsc/bin/python"
ldsc_path <- "ldsc/ldsc.py"
munge_path <- "ldsc/munge_sumstats.py"

merge_alleles <- "refs/ldsc/w_hm3.snplist"
ref_ld <- "refs/ldsc/eur_w_ld_chr/"
weight_ld <- "refs/ldsc/eur_w_ld_chr/"


file1 <- "data/ldsc/UKB_EURHGG_FinnGen_23andMe_noMHC_ldsc_formatted.sumstats.gz"

traits_dir <- "data/ldsc/other_traits"
output_dir <- "results/ldsc/genetic_correlation"


for (tmpFile in list.files(traits_dir)) {

    file2 <- paste0(traits_dir, "/", tmpFile)
    munge.out.file2 <- paste0(output_dir, "/", "tmp.munged")

    munge_command <- sprintf("%s %s --sumstats %s --out %s --merge-alleles %s --chunksize 500000",
                             python_path, munge_path, file2, munge.out.file2, merge_alleles)
    system(munge_command)


    munge.file2 <- paste0(output_dir, "/", "tmp.munged.sumstats.gz")
    output_path <- paste0(output_dir, "/", gsub(".ldsc_input", "", tmpFile))

    ldsc_command <- sprintf("%s %s --rg %s,%s --ref-ld-chr %s --w-ld-chr  %s --out %s",
                            python_path, ldsc_path, file1, munge.file2, ref_ld, weight_ld, output_path)
    system(ldsc_command)


    system(sprintf("rm %s", munge.file2))
}
