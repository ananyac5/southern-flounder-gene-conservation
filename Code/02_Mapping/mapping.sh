#!/bin/bash

cd /stor/work/Hofmann/Shared/Undergraduate_Students/FRI_BigData_Flounder_gene_conservation/mapping

mkdir -p mapping_result

# Creating, from reference genome, a only genes gtf
#awk '$3 == "gene"' \
#    reference_genome/ncbi_dataset/data/GCF_024713975.1/genomic.gtf \
#    > filtering/only_genes.gtf

# Looping through all samples
for file in ../data/fastq/*.fq.trim; do

    filename=$(basename "$file")
    sample_name="${filename%_bulk.fq.trim}"

    echo "Starting $sample_name"

    # Aligning sequencing reads for each sample against reference genome index
    STAR --runThreadN 32 \
        --genomeDir index_for_map \
        --readFilesIn "$file" \
        --outSAMtype BAM SortedByCoordinate \
        --outFileNamePrefix "mapping_result/${sample_name}_"

done
