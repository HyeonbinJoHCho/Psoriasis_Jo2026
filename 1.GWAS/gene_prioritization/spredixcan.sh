#!/bin/bash

script_path=MetaXcan/software
data=MetaXcan/data
gwas=data/METAL/UKB_EURHGG_FinnGen_23andMe/merged_rsID_numericP_addZ_MetaXcanHarmonized.tsv.gz
tissue=MetaXcan/data/models/eqtl/mashr/*.txt.gz
out=results/METAL/UKB_EURHGG_FinnGen_23andMe/MetaXcan

for f in $tissue
do
f1=${f##*/}
f2=${f1:0:-7}
python3 $script_path/SPrediXcan.py \
 --gwas_file $gwas \
 --snp_column snp \
 --effect_allele_column effect_allele \
 --non_effect_allele_column non_effect_allele \
 --zscore_column zscore \
 --model_db_path $data/models/eqtl/mashr/${f2}.db \
 --covariance $data/models/eqtl/mashr/${f2}.txt.gz \
 --keep_non_rsid --additional_output --model_db_snp_key varID \
 --throw \
 --output_file $out/SPrediXcan_${f2}.csv
done
