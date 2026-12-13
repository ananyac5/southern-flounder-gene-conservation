#!/bin/bash

cd /stor/work/Hofmann/Shared/Undergraduate_Students/FRI_BigData_Flounder_gene_conservation/

mkdir -p filtering/rg_fixed
mkdir -p filtering/duplicate_marking

for file in mapping/mapping_result/*.bam ; do

    filename=$(basename "$file")
    sample_name="${filename%_Aligned.sortedByCoord.out.bam}"

    echo "Starting $sample_name"

    # fixing the read group headers and creates a folder with the fixed datasets
    picard AddOrReplaceReadGroups \
        I="$file" \
        O="filtering/rg_fixed/${sample_name}_rg_fixed.bam" \
        RGID="$sample_name" \
        RGLB="$sample_name" \
        RGPL="ILLUMINA" \
        RGPU="$sample_name" \
        RGSM="$sample_name" \
        VALIDATION_STRINGENCY=LENIENT

    picard MarkDuplicates \
        I="filtering/rg_fixed/${sample_name}_rg_fixed.bam" \
        O="filtering/duplicate_mark/${sample_name}_dedup.bam" \
        M="filtering/duplicate_mark/${sample_name}_metrics.txt" \
        REMOVE_DUPLICATES=false

    picard SortSam \
        I="filtering/duplicate_mark/${sample_name}_dedup.bam" \
        O="filtering/duplicate_mark/${sample_name}_dedup_sorted.bam" \
        SORT_ORDER=coordinate

    rm "filtering/duplicate_mark/${sample_name}_dedup.bam"

    echo "Finished $sample_name"

done