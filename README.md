# Differential Gene Expression Analyzer

## Description

This interactive R Shiny application is designed for differential gene expression (DGE) analysis of bulk RNA-sequencing (RNA-seq) data using DESeq2. The application processes RNA-seq inputs and provides statistical analysis, interactive visualizations, and beginner-friendly interpretations to make transcriptomic data analysis more accessible for life science students and professionals with limited bioinformatics experience.

## 1. Project Overview

Differential gene expression (DGE) analysis is a computational approach used to identify genes that display significant differences in expression levels across biological conditions. It plays an important role in understanding gene regulation, cellular responses, and disease-associated molecular mechanisms.

DGE analysis is particularly beneficial in clinical research and drug development, as it allows researchers to investigate treatment-induced changes in gene expression and identify potential biomarkers of drug response.

This project aims to develop a user-friendly, R-based application that simplifies RNA-seq analysis by integrating data processing, normalization, statistical testing, and visualization into a single platform. The application also provides guided interpretations to help users, particularly those with limited bioinformatics experience, evaluate their results.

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

The application also accommodates other bulk RNA-seq datasets containing raw gene-count matrices and appropriate sample metadata. To demonstrate generalizability using an independent clinical dataset, another example is provided using GSE118719, obtained from NCBI GEO.

**Study:** *Transcriptomic Profiling of Nasopharyngeal Carcinoma and Normal Control Samples*

The dataset contains 11 human bulk RNA-seq biopsy samples divided into two clinical groups:

- Nasopharyngeal carcinoma (NPC) tissue (7 samples)
- Normal nasopharyngeal mucosal control tissue (4 samples)

**Dataset source:** https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE118719

### Additional Dataset

**Study:** *Human Airway Smooth Muscle Transcriptome Changes in Response to Asthma Medications*

The dataset contains 16 RNA-seq samples derived from primary human airway smooth muscle (HASM) cells across four donor cell lines, divided into four experimental conditions:

- Untreated control
- Albuterol (β2-agonist) (1 μM for 18 h)
- Dexamethasone (glucocorticoid) (1 μM for 18 h)
- Combined dexamethasone and albuterol treatment (18 h)

Each condition consists of four samples representing the four donor cell lines.

**Dataset source:** https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778

### Preparing Sample Metadata Using Universal Metadata Maker

Before performing differential gene expression analysis, users must prepare a **sample metadata file** containing information about the experimental conditions associated with each sample. This allows DESeq2 to identify the biological groups for statistical comparison.

To simplify this process, we have developed a companion application called **Universal Metadata Maker**, which allows users to assign individual samples to their corresponding experimental conditions and automatically generate a metadata file without manually writing R code.

**Access the application here: [Universal Metadata Maker](https://github.com/clarissanathania14/differential-gene-expression-analyzer/blob/main/metadata_maker.R)**

#### How to Generate Your Metadata File

1. Open **Universal Metadata Maker** using the link provided above.
2. Identify the sample IDs in your raw RNA-seq count matrix.
3. Assign each sample to its corresponding experimental condition using information from the original dataset source.
4. Generate and download the metadata file in CSV format (`.csv`).
5. Return to the Differential Gene Expression Analyzer and follow the upload instructions below.

The generated metadata file should contain at least the following columns:

| Column | Description |
|---|---|
| `sample_id` | Unique sample identifier matching the corresponding column name in the raw count matrix. |
| `condition` | Experimental condition assigned to each sample (e.g., Control or Treated). |
| `donor` (optional) | Donor or subject identifier for paired experimental designs, where supported by the analysis model. |

#### IMPORTANT: Required File Upload Order

> **WARNING: UPLOAD THE METADATA FILE BEFORE THE RAW RNA-SEQ DATASET.**
>
> The current beta version of the Differential Gene Expression Analyzer may crash or terminate unexpectedly if the raw count matrix is uploaded before the sample metadata file.
>
> **ALWAYS UPLOAD THE METADATA FILE FIRST, FOLLOWED BY THE RAW COUNT MATRIX.**

**Required upload sequence:**

**STEP 1 — UPLOAD THE METADATA FILE FIRST**

Upload the generated metadata CSV (`.csv`) under the **Sample Metadata** input field.

**STEP 2 — UPLOAD THE RAW RNA-SEQ DATASET SECOND**

Upload the raw RNA-seq count matrix under the **Raw Count Matrix** input field.

**STEP 3 — VERIFY THE EXPERIMENTAL CONDITIONS**

Ensure that the application correctly recognizes the experimental conditions and sample assignments.

**STEP 4 — RUN THE ANALYSIS**

Select the test and reference conditions, configure the statistical thresholds, and click **Run DESeq2 Analysis**.

**DO NOT UPLOAD THE RAW COUNT MATRIX FIRST.**

If the application closes unexpectedly, restart it and repeat the upload procedure in the correct order.

#### Important Considerations

- Sample IDs in the metadata must match the column names of the raw count matrix exactly.
- Each sample must be assigned to its correct experimental condition.
- Experimental group assignments must be verified against the original dataset documentation.
- Biological replicates are necessary to estimate variability and support reliable statistical analysis.
- Paired or repeated-measures datasets may require donor information and an appropriate statistical model.

**Disclaimer:** Universal Metadata Maker simplifies metadata creation but does not independently validate experimental assignments. Users remain responsible for ensuring that the generated metadata accurately reflects the original experimental design.

## 4. Software and R Packages Utilized

The application was developed using **R** in **RStudio** with the following packages:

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

**Step 4.** Open the repository folder in RStudio and launch the application.

If the working directory is set to the folder containing the application:

```r
shiny::runApp(".")
```

If the application is located in another folder:

```r
shiny::runApp("C:/Users/YourUsername/PathToRepository/differential-gene-expression-analyzer")
```

**Step 5.** Prepare and upload your data in the following order:

1. Generate your metadata file using [Universal Metadata Maker](INSERT_METADATA_MAKER_LINK_HERE).
2. **UPLOAD THE METADATA CSV FIRST.**
3. **UPLOAD THE RAW RNA-SEQ COUNT MATRIX SECOND.**
4. Verify the experimental conditions and sample assignments.
5. Select the experimental conditions to compare.
6. Configure the significance thresholds.
7. Click **Run DESeq2 Analysis**.
8. Explore the results through the visualization tabs.
9. Download the desired results and plots.

> **IMPORTANT: The metadata file must be uploaded BEFORE the raw count matrix. Uploading the dataset first may cause the current beta application to crash.**

**Disclaimer:** DESeq2 requires raw integer read counts rather than TPM, FPKM, or previously normalized expression values.

## 6. Current Limitations

The application is currently in **BETA stage, version 0.1**, and has the following limitations:

- It does not support single-cell RNA-seq or microarray datasets.
- Sample metadata must correctly match the input count matrix.
- The current version may terminate unexpectedly if the dataset is uploaded before its metadata file.
- Batch-effect adjustment and automatic gene annotation are not currently implemented.
- The application is intended for exploratory research and educational purposes, meaning results require appropriate biological interpretation and validation.

## 7. Contributors

Developed as part of the Linux and R Programming course at i3L University.

**Project contributors:**

- Amanda Wiranata
- Clarissa Nathania
- Najwa Raisa Putri

---

## 8. AI-Usage Disclosure

Generative AI tools, specifically ChatGPT (OpenAI), were utilized during the development of this project to assist with code generation, debugging, interface design, and language refinement. The project contributors remain responsible for reviewing, testing, and validating the application's functionality, statistical methodology, and scientific interpretations.
