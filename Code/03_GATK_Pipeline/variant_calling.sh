#!/bin/bash

cd /stor/work/Hofmann/Shared/Undergraduate_Students/FRI_BigData_Flounder_gene_conservation/ || exit 1

mkdir -p filtering/variant_calling

for file in filtering/cigar_reads/*_split.bam; do

    filename=$(basename "$file")
    sample_name="${filename%_split.bam}"
    output="filtering/variant_calling/${sample_name}.g.vcf.gz"

    if [[ -f "$output" ]] && gzip -t "$output" 2>/dev/null; then #this was added because previous code crashed and i didnt want to start from the beginning
        echo "Skipping existing GVCF: $sample_name"
        continue
    fi

    echo "Starting Variant Calling for $sample_name"

    rm -f "$output" "${output}.tbi" "${output}.idx"

    if gatk --java-options "-Xmx4g" HaplotypeCaller \
        -R reference_genome/ncbi_dataset/data/GCF_024713975.1/GCF_024713975.1_ASM2471397v2_genomic.fna \
        -I "$file" \
        -O "$output" \
        -ERC GVCF; then

        echo "Finished Variant Calling for $sample_name"
    else
        echo "FAILED Variant Calling for $sample_name"
        rm -f "$output"
    fi

done
