#!/bin/bash

cd /stor/work/Hofmann/Shared/Undergraduate_Students/FRI_BigData_Flounder_gene_conservation

mkdir -p filtering/prepped_files

#awk '$3 == "gene"' \
#    reference_genome/ncbi_dataset/data/GCF_024713975.1/genomic.gtf \
#    > filtering/only_genes.gtf


for file in filtering/duplicate_mark/*_dedup_sorted.bam ; do

    filename=$(basename "$file")
    sample_name="${filename%_dedup_sorted.bam}"

    echo "Starting $sample_name"

    bedtools intersect \
    -abam "filtering/duplicate_mark/${sample_name}_dedup_sorted.bam" \
    -b "filtering/only_genes.gtf" \
    > "filtering/prepped_files/${sample_name}_filtered.bam"

    echo "Finished $sample_name"

done

