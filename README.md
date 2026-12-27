# ERBB2-amplified vs non-amplified breast cancer (TCGA, validated in METABRIC)

Code for ANAT40040 Assignment 2. The analysis compares gene expression between ERBB2-amplified and non-amplified primary breast tumours in the TCGA PanCancer Atlas cohort, and then checks whether two findings (the differentially expressed genes and a LASSO survival model) are reproduced in the independent METABRIC cohort.

## Repository contents

| File | Description |
|---|---|
| `analysis.Rmd` | The complete analysis in one R Markdown file. Knitting it produces every figure and table in the report. |
| `analysis.html` | The knitted output of `analysis.Rmd`, showing the code together with its results. Download and open it in a browser to see the full analysis without running it. |
| `report.pdf` | The written report. |
| `README.md` | This file. |

The data are not included because several files are over GitHub's 100 MB limit (see below).

## What `analysis.Rmd` does

| Section | What it does | Report output |
|---|---|---|
| 1. Data loading and sample matching | Reads the TCGA RNA-seq, copy-number and clinical files, removes empty and duplicated gene symbols, matches samples across files, and classes tumours as amplified if the ERBB2 CNA value is > 0. | - |
| 2. Cohort and data exploration | Checks behind statements in the report: CNA call distribution, ERBB2 expression by CNA call, subtype by ERBB2 group, age, deaths and follow-up. | - |
| 3. Differential expression | Rounds RSEM values, filters low-expression genes and runs DESeq2 (amplified vs non-amplified). DE = adjusted p < 0.05 and \|log2FC\| > 1. | - |
| 4. Top 10 DE genes | Ranks DE genes by absolute fold change and adds gene names and chromosome bands. | Table 1, Figure 1 |
| 5. Pathway enrichment | Over-representation analysis (GO Biological Process and KEGG) of the up- and down-regulated genes with clusterProfiler. | Figure 2 |
| 6. VST, PCA and heatmap | Variance-stabilising transformation, PCA coloured by ERBB2 status and subtype, heatmap of the top 30 DE genes, and DE gene scores by subtype. | Figures 3 and 4, Table 3 |
| 7. LASSO Cox regression | LASSO-penalised Cox model of overall survival using VST values of the DE genes (glmnet, 10-fold cross-validation), then median-split Kaplan-Meier curves. | Table 4, Figure 5 |
| 8. METABRIC validation | (1) Welch t-tests of the TCGA DE genes in METABRIC and (2) the TCGA risk score applied to METABRIC patients without refitting. | Table 5, Figures 6 and 7 |
| 9. Key results summary | Prints every number quoted in the report in one table. | - |

## How to reproduce the analysis

### 1. Download the data

Download both studies from cBioPortal:

- TCGA: <https://www.cbioportal.org/study/summary?id=brca_tcga_pan_can_atlas_2018>
- METABRIC: <https://www.cbioportal.org/study/summary?id=brca_metabric>

Unzip them and create a `data/` folder next to `analysis.Rmd` containing these six files:

```
data/
├── brca_tcga_pan_can_atlas_2018/
│   ├── data_mrna_seq_v2_rsem.txt
│   ├── data_cna.txt
│   └── data_clinical_patient.txt
└── brca_metabric/
    ├── data_mrna_illumina_microarray.txt
    ├── data_cna.txt
    └── data_clinical_patient.txt
```

### 2. Install the R packages

The analysis was run with R 4.6.1.

```r
install.packages(c("BiocManager", "ggplot2", "ggrepel", "pheatmap", "glmnet",
                   "survival", "survminer", "knitr", "rmarkdown"))
BiocManager::install(c("DESeq2", "clusterProfiler", "org.Hs.eg.db", "enrichplot"))
```

KEGG enrichment downloads pathway data from the KEGG website, so an internet connection is needed.

### 3. Run

Open `analysis.Rmd` in RStudio and click **Knit**, or run `rmarkdown::render("analysis.Rmd")` from the folder containing it.

This produces `analysis.html` (the code with its output) and writes the report figures to `figures/` and tables to `tables/`. The first run takes about 15 minutes, mostly for DESeq2 and for reading the METABRIC microarray file. All file paths are relative to the folder containing `analysis.Rmd`, and the random seed is fixed so the LASSO results are reproducible.
