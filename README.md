# AS_project

​	Ankylosing spondylitis (AS) is primarily a genetic chronic inflammatory disease, but it is also influenced by environmental factors such as gut microbial dysbiosis. This project involves metagenomic data analysis of both human cohorts with AS and AS model mice. The specific content mainly consists of the following three parts.

## 01_Quantification_pipeline

This section implements pipelines for quantification of human or murine metagenomic samples using both reference-based and reference-free approaches.

- **`1_preprocessing.sh`**: Performs quality control and adapter trimming of raw metagenomic reads using KneadData.
*   **`2.1_referenceBase.sh`**: Quantifies species relative abundance against a reference database using mOTUs and Metaphlan4.
*   **`2.2_referenceFree.sh`**: Conducts *de novo* assembly to generate high-quality metagenome-assembled genomes (MAGs) and quantifies strain relative abundance using DiTASiC.

## 02_Data_processing

This section contains scripts for differential abundance analysis of human cohort data (including meta-analysis) and murine experimental data.

- **`cohorts_analysis.R`**: Identifies differentially abundant species/strains between Ankylosing Spondylitis (AS) patients and healthy controls using the Wilcoxon rank-sum test and performs meta-analysis across cohorts using the `metafor` R package.
*   **`mice_analysis.R`**: Identifies differentially abundant species across time points and treatment groups in murine models using Deseq2 package.

## 03_Figures

This section contains R scripts generating publication-quality visualizations based on the results from sections 01 and 02.

- **`Figure1.ipynb`**: Visualizes metagenomic profiling results from human cohort analyses.
*   **`Figure3.ipynb`**: Visualizes metagenomic profiling results from murine model analyses.
*   **`Figure4.ipynb`**: Visualizes functional profiling results from human cohorts.