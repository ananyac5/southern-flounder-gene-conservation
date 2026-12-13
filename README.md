# Southern Flounder Gene Conservation Across Developmental Stages

**Developmental Transcriptomics, Bioinformatics, and Sequence Variation Analysis | University of Texas at Austin**

**Research Team:** Sai Ananya Chintalapati, Hedi El Matri, and Jace Ramos  
**Research Program:** Freshman Research Initiative (FRI) — Big Data in Biology  
**Research Laboratory:** Hofmann Lab, The University of Texas at Austin

---

## Project Overview

This undergraduate computational biology research project investigates patterns of gene expression and detectable sequence variation throughout Southern flounder (*Paralichthys lethostigma*) development.

Southern flounder undergo dramatic metamorphosis, including eye migration, body flattening, and changes in pigmentation. These developmental transitions provide an opportunity to investigate how gene regulation and sequence variation differ across developmental stages.

Using RNA sequencing data from **153 Southern flounder larvae across eight developmental stages**, our team combined differential gene expression analysis, statistical comparisons, unsupervised clustering, and variant identification to explore patterns associated with development and potential evolutionary constraints.

## Research Objectives

1. Identify changes in gene expression across Southern flounder developmental stages.
2. Characterize SNP and indel variation across development.
3. Investigate relationships between gene expression patterns and detected sequence variation, particularly during metamorphosis.

## Dataset

The Hofmann Lab provided a 3′ TagSeq dataset consisting of 153 whole-larva samples collected at eight developmental stages.

| Developmental Stage (dpf) | Samples |
|---|---:|
| 6 | 9 |
| 13 | 9 |
| 20 | 8 |
| 27 | 9 |
| 34 | 28 |
| 41 | 30 |
| 48 | 30 |
| 55 | 30 |
| **Total** | **153** |

The metamorphic period examined in this study spans approximately **27–41 days post-fertilization (dpf)**.

Because TagSeq targets the 3′ ends of transcripts, it supports gene expression quantification but provides limited coverage for identifying variants across entire genes.

## Methods and Tools

### 1. Gene Expression Analysis

**Tools:** R, DESeq2, UpSetR, statistical analysis, k-means clustering

- Performed differential expression analysis using DESeq2 on unnormalized gene counts, with normalization carried out within DESeq2.
- Identified significant differentially expressed genes using adjusted p-value < 0.05 and absolute log2 fold change > 1.
- Generated UpSetR visualizations of the 20 largest intersections of upregulated and downregulated gene sets across seven comparisons relative to 6 dpf.
- Compared 53 candidate essential genes and 63 candidate developmental genes with non-annotated reference gene groups.
- Used 500 gene-label permutations per developmental stage to establish reference limits for differences in median expression.
- Calculated Spearman correlations to investigate associations between developmental age and expression differences.
- Applied k-means clustering to identify five distinct gene expression trajectories.

### 2. Sequence Variation Analysis

**Tools:** STAR, FastQC, Picard, bedtools, GATK, BCFtools, Bash, R

- Aligned TagSeq reads to the Olive flounder (*Paralichthys olivaceus*) reference genome using STAR.
- Prepared alignments using read-group assignment, duplicate marking, and gene-based read filtering.
- Identified SNPs and indels using GATK and BCFtools pipelines.
- Applied variant-quality filtering and annotation procedures.
- Summarized gene-level variant counts across developmental stages.
- Examined sequence variation among differentially expressed genes and across expression-based gene clusters.
- Analyzed observed nonsynonymous-to-synonymous variant count ratios.

## Key Findings

### Differential Gene Expression

The number of genes differentially expressed relative to 6 dpf generally increased in later developmental-stage comparisons.

- Upregulated genes increased from **369 at 13 dpf to 2,923 at 55 dpf**.
- Downregulated genes increased from **127 at 13 dpf to 2,696 at 55 dpf**.
- Downregulated genes outnumbered upregulated genes at 27 and 34 dpf.

The UpSetR analysis identified 205 genes significantly upregulated in all seven comparisons and an intersection of 745 genes significantly downregulated in each of the five comparisons from 27 through 55 dpf.

### Candidate Gene Expression

Candidate essential genes generally exhibited slightly lower median expression than their non-annotated reference group, while candidate developmental genes showed larger negative expression differences.

Neither candidate group showed a statistically significant Spearman correlation between developmental age and the difference in median expression.

Non-annotated genes were used as a reference group and a provisional placeholder for nonessential genes; they were **not experimentally confirmed to be nonessential**.

### Developmental Expression Clusters

K-means clustering identified five groups of genes with distinct expression trajectories.

Some clusters showed declining expression during development, while others exhibited increased expression during later developmental stages.

These contrasting patterns highlight the diversity of gene expression changes associated with Southern flounder development.

### SNP and Indel Variation

Both GATK and BCFtools analyses identified a substantial decrease in detected SNP and indel counts between 27 and 34 dpf.

When variant trajectories were examined across the five gene expression clusters, each cluster showed a decrease in detectable variant counts around metamorphosis, despite differences in expression patterns.

These results suggest that metamorphosis is associated with substantial changes in both gene expression and detectable sequence variation.

## Limitations

Several limitations are important when interpreting these findings:

- TagSeq provides limited coverage of complete gene sequences, restricting variant detection.
- The Olive flounder reference genome may introduce cross-species mapping bias.
- Differences in transcript abundance and sequencing coverage may affect the number of detected variants.
- Only a subset of genes in each expression cluster had corresponding variant trajectories.
- The observed nonsynonymous-to-synonymous variant count ratio is not equivalent to a formal dN/dS estimate.

Consequently, differences in detected variant counts cannot independently establish stronger evolutionary conservation at specific developmental stages.

## Repository Structure

**Code/** — R and Bash scripts for gene expression, read mapping, GATK analysis, and BCFtools analysis.

- `01_Gene_Expression/`
- `02_Mapping/`
- `03_GATK_Pipeline/`
- `04_BCFtools_Pipeline/`

**Figures/** — Visualizations from differential expression, candidate gene comparisons, clustering, and sequence variation analyses.

- `01_Gene_Expression/`
- `02_Sequence_Variation/`

**Presentation/** — Final collaborative research presentation.

The scripts preserve the original research computing environment and may require access to the corresponding reference files, input datasets, software dependencies, and directory structure to execute successfully. The repository is intended to document the analytical workflow rather than provide a fully self-contained reproducible dataset.

## Research Contributions

This project was completed collaboratively by **Sai Ananya Chintalapati, Hedi El Matri, and Jace Ramos** through the Freshman Research Initiative at The University of Texas at Austin.

The project also involved collaborative interpretation of gene expression and sequence variation findings, preparation of a research manuscript, and presentation of the final results.

## Conclusion

Our findings identify metamorphosis as an important period of change in Southern flounder gene expression and detectable sequence variation.

Although several developmental patterns were observed, the results do not conclusively establish whether a particular model of evolutionary conservation explains Southern flounder development.

This research provides a foundation for future investigations of developmental transcriptomics, sequence variation, and evolutionary constraints in flatfish.

---

**University of Texas at Austin | Freshman Research Initiative — Big Data in Biology | 2026**
