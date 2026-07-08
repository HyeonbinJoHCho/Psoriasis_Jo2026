#/bin/bash
#SBATCH -J plink
#SBATCH -p cpu
#SBATCH -o ./%j_%x.out
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8

N_THREADS=8
export MKL_NUM_THREADS=$N_THREADS
export NUMEXPR_NUM_THREADS=$N_THREADS
export OMP_NUM_THREADS=$N_THREADS

plink2 --bfile data/Psoriasis/UKB_GWAS/UKB_for_psoriasis_app4 \
      --not-chr 6 \
      --make-bed \
      --threads 8 \
      --out data/Psoriasis/UKB_GWAS/UKB_for_psoriasis_app4_noMHC_tmp

plink2 --bfile data/Psoriasis/UKB_GWAS/UKB_for_psoriasis_app4 \
      --chr 6 --exclude range <(echo -e "6\t28477797\t33448354") \
      --make-bed \
      --threads 8 \
      --out data/Psoriasis/UKB_GWAS/UKB_for_psoriasis_app4_noMHC_chr6

plink --bfile data/Psoriasis/UKB_GWAS/UKB_for_psoriasis_app4_noMHC_tmp --bmerge data/Psoriasis/UKB_GWAS/UKB_for_psoriasis_app4_noMHC_chr6.bed data/Psoriasis/UKB_GWAS/UKB_for_psoriasis_app4_noMHC_chr6.bim data/Psoriasis/UKB_GWAS/UKB_for_psoriasis_app4_noMHC_chr6.fam --make-bed --out data/Psoriasis/UKB_GWAS/UKB_for_psoriasis_app4_noMHC_final
