# Differential Gene Expression Analyzer

## Description
This interactive R Shiny application is designed for differential gene expression (DGE) analysis of bulk RNA-sequencing (RNA-seq) data using DESeq2. The application processes RNA-seq inputs and displays statistical analysis, interactive visualizations and beginner-friendly interpretation outputs to make transcriptomic data analysis more accessible for life science students or professionals with limited bioinformatics experience.

## 1. Project Overview

Differential gene expression (DGE) analysis is a computational approach used to identify genes that display significant differences in expression levels across biological conditions. It plays an important role in navigating gene regulation, cellular responses and disease-associated molecular mechanisms. DGE analysis is particularly beneficial in clinical settings, particularly drug development, as it allows the evaluation of drug efficacy based on changes in gene expression levels following treatment.

This project aims to develop a user-friendly, R-based application that simplifies RNA sequencing analysis by integrating data processing, normalization, statistical testing and visualization into a single platform. The application also provides guided interpretations to help users, particularly those with limited bioinformatics experience, evaluate their results.

## 2. Key Features

The application processes RNA-seq inputs and generates the following outputs:

| Output | Description |
|---|---|
| **Differential Expression Table** | Displays gene IDs, mean normalized counts, log2 fold changes, p-values, and adjusted p-values. |
| **Volcano Plot** | Visualizes the magnitude and statistical significance of gene expression changes. |
| **PCA Plot** | Illustrates sample clustering and variation in gene expression profiles. |
| **Expression Heatmap** | Visualizes relative gene expression patterns and clustering across samples. |
| **Boxplot** | Compares gene expression distributions across samples. |
| **MA Plot** | Displays log2 fold changes relative to average gene expression levels. |

Additional features include:

- Uploading raw RNA-seq count matrices in CSV, TXT, TSV, or compressed GZ formats
- Selecting experimental conditions for pairwise comparisons
- Adjusting statistical significance thresholds
- Displaying sample distributions across experimental conditions
- Providing simple interpretations for each analysis output
- Downloading differential expression tables, normalized counts, and visualizations

## 3. Dataset & Metadata

The application is developed and demonstrated using **GSE231397**, obtained from the National Center for Biotechnology Information (NCBI) Gene Expression Omnibus (GEO).

**Study:** *Effects of Estradiol and Fulvestrant on Gene Expression in Steroid-Deprived MCF-7 Cells*

The dataset contains 12 RNA-seq samples derived from estrogen receptor-positive (ER+) MCF-7 breast cancer cells, divided into four experimental conditions:

- Vehicle control (DMSO)
- Estradiol (E2)
- Fulvestrant
- Combined estradiol and fulvestrant treatment

Each condition consists of three biological replicates.

**Dataset source:** https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE231397

The application also caters to other bulk RNA-seq datasets containing raw gene-count matrices and appropriate sample metadata. To demonstrate the generalizability on external clinical datasets, which are separate from the dataset used to build the tool, another example is provided using GSE118719, obtained from NCBI-GEO.
**Study:** *Transcriptomic Profiling of Nasopharyngeal Carcinoma and Normal Control Samples*

Sequenced on the Illumina HiSeq 4000, the dataset contains 11 human bulk RNA-seq biopsy samples divided into two clinical groups:
- Nasopharyngeal carcinoma (NPC) tissue (7 samples)
- Normal nasopharyngeal mucosal control tissue (4 samples).

**Dataset source:** https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE118719

Additional Dataset:
**Study:** *Human Airway Smooth Muscle Transcriptome Changes in Response to Asthma
Medications*
The dataset contains 16 RNA-seq samples derived from primary human airway smooth muscle
(HASM) cells across four donor cell lines, divided into four experimental conditions:
- Untreated control (analogous to the vehicle/baseline reference group)
- Albuterol (β2-agonist) (1 μM for 18 h)
- Dexamethasone (glucocorticosteroid) (1 μM for 18 h)
- Combined dexamethasone and albuterol treatment (18 h)
- Each condition consists of three biological replicates.

**Dataset source:** https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778

**If you want to upload your own dataset, please have your own metadata ready before inputting your own dataset**
You may use this code:

metadata <- data.frame(
  sample_id = paste0("GSM", 1275862:1275877),
  condition = rep(
    c("Untreated", "Dexamethasone",
      "Albuterol", "Albuterol_Dexamethasone"),
    times = 4
  )
)

write.csv(
  metadata,
  "GSE52778_metadata.csv",
  row.names = FALSE
)
write.csv(
  metadata,
  "GSE52778_metadata.csv",
  row.names = FALSE
)
getwd()
write.csv(
  metadata,
  "C:/Users/**your working directory**/Downloads/GSE52778_metadata.csv",
  row.names = FALSE
)

## 4. Software and R Packages Utilized

The application was developed in **Rstudio** using **R** in and the following packages:

- **shiny:** Interactive graphical user interface
- **bslib:** Dashboard layout and styling
- **DESeq2:** Normalization and differential gene expression analysis
- **ggplot2:** Statistical data visualization
- **pheatmap:** Hierarchical clustering and expression heatmaps
- **DT:** Interactive, searchable data tables

## 5. Installation and Usage Guide

**Step 1.** Install R and RStudio.

**Step 2.** Install the required packages by executing the following commands in RStudio:

```r
install.packages(c("shiny", "bslib", "ggplot2", "DT", "pheatmap"))
install.packages("BiocManager")
BiocManager::install("DESeq2")
```

**Step 3.** Download or clone this GitHub repository.

**Step 4.** Open the repository folder in RStudio and launch the application:

```r
If the working directory is set to the designated folder containing the application:
shiny::runApp(".")

If the application in another folder:
shiny::runApp("C:/Users/<YourUsername>/<PathToRepository>/differential-gene-expression-analyzer")
```

**Step 5.** Within the application:

1. Upload a raw gene-count matrix and sample metadata (if necessary).
2. Select the experimental conditions to compare.
3. Configure the significance thresholds.
4. Click **Run DESeq2 analysis**.
5. Explore the results through the different visualization tabs.
6. Download the desired results and plots.

**Disclaimer:** DESeq2 requires raw integer read counts rather than TPM, FPKM or previously normalized expression values.

## 6. Current Limitations

The application is currently in BETA stage version 0.1 and has the following limitations:

- It does not support single-cell RNA-seq or microarray datasets.
- Sample metadata must correctly match the input count matrix.
- Batch-effect adjustment and automatic gene annotation are not currently implemented.
- The application is intended for exploratory research and educational purposes, meaning results require appropriate biological interpretation and validation.

## 7. Contributors

Developed as part of completion for the Linux and R Programming course at i3L University

**Project contributors:**

- Amanda Wiranata
- Clarissa Nathania
- Najwa Raisa Putri
  
---
## 8. AI-Usage Disclosure

Generative AI tools, specifically ChatGPT (OpenAI), were utilized during the development of this project to assist with code generation, debugging, interface design and language refinement. The project contributors remain responsible for reviewing, testing and validating the application's functionality, statistical methodology and scientific interpretations. 
