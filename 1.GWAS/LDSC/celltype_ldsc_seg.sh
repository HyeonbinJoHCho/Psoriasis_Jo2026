#!/bin/bash

python_path=/data1/hyunbin/antihyp_psoriasis/conda_envs/ldsc/bin/python
ldsc_path=ldsc/ldsc.py


summary_file="data/ldsc/UKB_EURHGG_FinnGen_23andMe_merged.sumstats.gz"

ref_ld="refs/ldsc/baselineLD_v2.2/baselineLD."
weight_ld="refs/ldsc/weights_hm3_no_hla/weights."
cts_ld="refs/ldsc/cts/"

out_path="results/LDSC_SEG/UKB_EURHGG_FinnGen_23andMe_METAL_celltype"



cts_name="
Cahoy
Multi_tissue_gene_expr
Multi_tissue_chromatin
GTEx_brain
ImmGen
Corces_ATAC
"

for FILE_NAME in ${cts_name}
do
echo "******************${FILE_NAME}*******************"
${python_path} ${ldsc_path} \
 --h2-cts ${summary_file} \
 --ref-ld-chr ${ref_ld} \
 --w-ld-chr ${weight_ld} \
 --ref-ld-chr-cts ${cts_ld}/${FILE_NAME}.ldcts.path \
 --out ${out_path}_${FILE_NAME}
done
