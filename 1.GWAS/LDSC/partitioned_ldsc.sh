#!/bin/bash

python_path=/data1/hyunbin/antihyp_psoriasis/conda_envs/ldsc/bin/python
ldsc_path=ldsc/ldsc.py


summary_file="data/ldsc/UKB_EURHGG_FinnGen_23andMe_merged.sumstats.gz"

ref_ld="refs/ldsc/baselineLD_v2.2/baselineLD."
weight_ld="refs/ldsc/weights_hm3_no_hla/weights."
frqfile_chr="refs/ldsc/1000G_Phase3_frq/1000G.EUR.QC."

out_path="results/partition_ldsc/UKB_EURHGG_FinnGen_23andMe_METAL_baselineLD_v2.2"

${python_path} ${ldsc_path} \
	--h2 ${summary_file} \
	--ref-ld-chr ${ref_ld} \
	--w-ld-chr ${weight_ld} \
	--overlap-annot \
    --print-coefficients \
	--frqfile-chr ${frqfile_chr} \
	--out ${out_path}
