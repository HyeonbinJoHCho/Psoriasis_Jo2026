#!/bin/sh
#SBATCH -J scoring.METAL_to_UKBfullsamplesize
#SBATCH -p cpu
#SBATCH -o ./%j_%x.out
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2


cat Psoriasis_FinnGenEURHGG_to_UKB/Psoriasis_FinnGenEURHGG_to_UKB_pst_eff_a1_b0.5_phiauto_chr*.txt > Psoriasis_FinnGenEURHGG_to_UKB/Psoriasis_FinnGenEURHGG_to_UKB_pst_eff_a1_b0.5_phiauto_chrAll.txt


bfile=data/Psoriasis/UKB_GWAS/UKB_for_psoriasis_app4
plink --bfile ${bfile} \
      --score Psoriasis_FinnGenEURHGG_to_UKB/Psoriasis_FinnGenEURHGG_to_UKB_pst_eff_a1_b0.5_phiauto_chrAll.txt 2 4 6 \
      --out PRScs_out/FinnGenEURHGG_to_UKB_PRScs
