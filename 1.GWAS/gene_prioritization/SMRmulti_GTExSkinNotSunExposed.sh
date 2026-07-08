#!/bin/bash
#SBATCH -J log_SMRmulti_skin_Pso
#SBATCH -p cpu
#SBATCH -o ./%x_%j.out
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --time=07-00:00:00


SMR=smr-1.3.1

bfile_for_LD="refs/LD/UKB.test10k"
GWAS_path="data/Psoriasis/METAL/UKB_EURHGG_FinnGen_23andMe/UKB_EURHGG_FinnGen_23andMe_merged_rsID_numericP_cojo_singleRSID.ma"


target_QTL_path="refs/GTEx/v8/GTEx_v8_cis_eqtl_BESD/Skin_Not_Sun_Exposed_Suprapubic/Skin_Not_Sun_Exposed_Suprapubic"
SMR_out_path="results/METAL/UKB_EURHGG_FinnGen_23andMe/SMR"

beqtl_path="${target_QTL_path}"
${SMR} --bfile ${bfile_for_LD} \
    --gwas-summary ${GWAS_path} \
    --beqtl-summary ${beqtl_path} \
    --set-wind 1000 \
    --ld-multi-snp 0.2 \
    --smr-multi \
    --out ${SMR_out_path}/GTEX_skinNosun_smr \
    --thread-num 8
