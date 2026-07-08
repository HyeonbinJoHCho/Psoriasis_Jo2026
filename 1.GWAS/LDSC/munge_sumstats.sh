#!/bin/bash

python_path=/data1/hyunbin/antihyp_psoriasis/conda_envs/ldsc/bin/python
munge_path=ldsc/munge_sumstats.py

merge_alleles=refs/ldsc/w_hm3.snplist


${python_path} ${munge_path} \
	--sumstats "data/METAL/UKB_EURHGG_FinnGen_23andMe_merged_rsID_numericP.tsv.gz" \
	--N-col N \
	--out "data/ldsc/UKB_EURHGG_FinnGen_23andMe_merged" \
	--a1 ALT \
	--a2 REF \
	--p P \
	--frq FRQ \
	--signed-sumstats BETA,0 \
    --merge-alleles ${merge_alleles} \
    --chunksize 500000
