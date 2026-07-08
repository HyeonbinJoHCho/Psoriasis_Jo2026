#!/bin/bash
#SBATCH -J COJO_parallel
#SBATCH -p cpu
#SBATCH -o ./%x_%j.out
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16


gcta_path=gcta64
bfile_path="refs/LD/UKB.test10k"

gwas_dir="data/COJO_formatted"
out_dir="data/COJO_output"


for myGWAS_path in ${gwas_dir}/*.ma
do
    filename=$(basename "${myGWAS_path}")
    PREFIX="${filename%.ma}"

    echo "Running COJO for: ${PREFIX}"
    mkdir -p ${out_dir}/${PREFIX}

    for CHR in {1..22}
    do
        srun -n1 -N1 -c 2 --exclusive \
            ${gcta_path} \
            --bfile ${bfile_path} \
            --chr ${CHR} \
            --maf 0.01 \
            --cojo-file ${myGWAS_path} \
            --cojo-slct \
            --out ${out_dir}/${PREFIX}/${PREFIX}_chr${CHR} &
    done

    wait
    echo "Finished: ${PREFIX}"
done

echo "=== ALL COMPLETE ==="
