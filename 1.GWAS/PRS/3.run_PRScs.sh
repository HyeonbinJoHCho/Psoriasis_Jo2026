#!/bin/sh
#SBATCH -J PRScs.23andMe_to_UKB
#SBATCH -p cpu
#SBATCH -o ./%j_%x.out
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4

N_THREADS=4
export MKL_NUM_THREADS=$N_THREADS
export NUMEXPR_NUM_THREADS=$N_THREADS
export OMP_NUM_THREADS=$N_THREADS


bim_prefix="data/Psoriasis/UKB_GWAS/UKB_for_psoriasis"
sst_file="data/sumstat/Psoriasis_METAL_excludeUKB23andMe_rsID_plim_1e300_FRQ1e2_PRScs_formatted.tsv"
n_gwas=80981

python PRScs/PRScs.py \
	--ref_dir=PRScs/ldblk/ldblk_1kg/ldblk_1kg_eur \
	--bim_prefix=${bim_prefix} \
	--sst_file=${sst_file} \
	--n_gwas=${n_gwas} \
	--out_dir="./Psoriasis_FinnGenEURHGG_to_UKB"
