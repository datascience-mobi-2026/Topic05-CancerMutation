# Topic 05: Cancer Mutation Data

============================================================

## *Project overview and guidelines*

-   [Introduction](#introduction)

-   [Objective](#objective)

-   [Description of datasets](#description-of-datasets)

-   [Literature review](#literature-review)

-   [How to structure your project](#how-to-structure-your-project)

    -   [Project proposal](#project-proposal)

    -   [Project](#project)


### Supervisors

----------

* Daniel Hübschmann (d.huebschmann@dkfz-heidelberg.de)
* Anastasia Sedlmeier (a.sedlmeier@dkfz-heidelberg.de)
* Niklas Schmidt (niklas.schmidt@stud.uni-heidelberg.de)




### Introduction

------------

Cancer is a disease of the genome, driven by the accumulation of genetic 
mutations — alterations in the DNA sequence — that disrupt the normal, tightly 
regulated processes of cell growth, division, and death. While cells possess 
sophisticated repair mechanisms to fix DNA errors, mutations can arise through 
random replication mistakes, environmental exposures (such as UV radiation or 
tobacco smoke), or, in rarer cases, inherited genetic changes. These changes 
primarily impact two categories of genes: oncogenes, which act as gas pedals 
that drive uncontrolled growth when activated, and tumor suppressor genes, 
which act as brakes that fail to stop abnormal proliferation. As these genetic 
alterations accumulate, they allow cells to bypass normal biological 
constraints, leading to the rapid clonal expansion and evolution characteristic 
of malignant tumors.

Most of the oncogenic mutations (mutations that contribute to the occurrence of 
cancer) are somatic, i.e., the have arisen in the precursor cell of the cancer 
during the lifetime of the patient. In some cases, however, predisposing 
mutations are present in the germline, i.e., those are mutations present in all 
cells of an individual.

The technical development of Next Generation Sequencing (NGS) has opened the 
possibility to characterize large sets of mutation calls in cancer patients and 
cohorts, with whole genome sequencing (WGS) offering the possibility to call 
all mutations in a cancer genome and whole exome sequencing (WXS) offering the 
possibility to call at least all coding mutations. Of note, in order to be able 
to make the difference between germline and somatic mutations, it is important 
to sequence both the tumor sample and non-tumorous cells from the same patient, 
often referred to as "matched normal control".

There are different classes of mutations which can be detected from DNA 
sequencing:
- single nucleotide variants (SNVs): point mutations where one nucleotide is 
exchanged by another one
- small insertions and deletions (Indels): "small" usually refers to 20 - 50 
base pairs. Both small insertions and deletions can either lead to a frameshift 
of the reading frame, or not.
- somatic copy numer aberrations (sCNAs): larger gains or losses of genomic 
segments, incorporating, e.g., exons, genes or even whole chromosome arms
- structural variants: variants that involve breaks, e.g., translocations 
between different chromosomes, or inversions. These may lead to fusion gene 
products, but fusion genes are more reliably detected from RNA sequencing.

In order to characterize cancer more precisely, it is informative to not only 
study mutations in DNA, but to also investigate gene expression data from RNA. 
Mutations in DNA may leave an imprint on gene expression, but the overall gene 
expression in a given sample is modulated by many different factors (known and 
unknown).


### Objectives and work plan

------------------------


* Investigating small variant data (SNVs and Indels)
  + What is an oncoprint? Which ordering scheme is used for rows and for 
  columns?
  + Implement your own function to visualise the SNV data as an "oncoprint" 
  + What are the recurrent SNV aberrations in the assigned cancer cohort?
  + Are there any mutually exclusive or co-occurring genes?

* Investigating sCNA data (Masked Copy Number Segment)
  + What are the recurrent sCNA aberrations in the assigned cancer cohort?
  + Implement a new function or extend your existing oncoprint function to 
  add a visualization of the sCNA data to the "oncoprint" generated in the 
  previous task 

* Integration of mutation and gene expression data
  + Explore gene expression data of the assigned cancer cohort
  + Can you identify links between the different data layers (mutation and gene 
  expression), e.g., a genotype-phenotype correlation?
  + Can you assess statistical significance?


### Software and R Packages

------------------------

Before starting coding: as we will use functionality from Bioconductor packages, 
please be aware that the current version is **BiocManager 3.22**, which in turn 
requires at least **R version 4.5.0** or newer (the current R version being 
**R version 4.5.0**). Using older versions may still work, but might require 
fine tuning in order to ensure full functionality. 

We will be using the following R packages for cancer genomic analysis:

* `TCGAbiolinks`: querying, downloading, and preparing 
**The Cancer Genome Atlas (TCGA)** data from the 
[GDC Data Portal](https://portal.gdc.cancer.gov/).
* `maftools`: Essential for analyzing and visualizing 
**Mutation Annotation Format (MAF)** files.
* `SummarizedExperiment`: object for storing high-throughput data. 


Installing the packages via BiocManager:
```r
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install(c("TCGAbiolinks", "maftools", "SummarizedExperiment"))
```

### Description of datasets

-----------------------

Cancer genomic analysis starts from raw data files (.fastq or .bam). However, 
such analysis requires high computation power. As for this project we will be 
using the computing powers of your own machines, we will instead begin our 
analysis directly with a matrix instead of the raw data. 
We will use the open-acess (somatic) **The Cancer Genome Atlas (TCGA)**  data 
of solid cancers accessible via Genomic Data Commons 
[(GDC) Data Portal](https://portal.gdc.cancer.gov/).

Each group will focus on their own cancer cohort:

* Cervical Squamous Cell Carcinoma & Endocervical Adenocarcinoma 
(TCGA-CESC, n=304)
* Kidney Renal Papillary Cell Carcinoma (TCGA-KIRP, n=291)
* Soft Tissue Sarcoma (TCGA-SARC, n=261)
* Esophageal Carcinoma (TCGA-ESCA, n=185)
* Pancreatic Adenocarcinoma (TCGA-PAAD, n=185)
* Rectum Adenocarcinoma (TCGA-READ, n=172)

All data can be retrieved directly from the GDC using the 
TCGAbiolinks::GDCquery() function. The first step will be assembling a query 
from GDC, then downloading the TCGA data for the cohort of interest, and then 
reformatting the data into the desired Mutation Annotation Format (MAF), a 
tab-delimited text file format:

```r
# Example for Soft Tissue Sarcoma cohort, replace with your TCGA cohort name 
project <- "TCGA-SARC" 

# Query for Somatic Mutations (Masked Somatic Mutation)
query_maf <- GDCquery(
  project = project,
  data.category = "Simple Nucleotide Variation",
  access = "open", # "open" for masked MAF
  data.type = "Masked Somatic Mutation",
  workflow.type = "Aliquot Ensemble Somatic Variant Merging and Masking"
)

# Download and Prepare MAF data
GDCdownload(query_maf)
maf_data <- GDCprepare(query_maf)
```

Retrieving sCNA Data:

```r
# Query for Copy Number Segments (hg38 harmonized)
query_cnv <- GDCquery(
  project = project,
  data.category = "Copy Number Variation",
  access = "open",
  data.type = "Masked Copy Number Segment"
)

# Download and Prepare CNV data
GDCdownload(query_cnv)
cnv_data <- GDCprepare(query_cnv)
```

For sCNA data, GISTIC (Genomic Identification of Significant Targets In Cancer), 
version 2.0 can be used to identify significantly amplified or deleted areas of 
the genome across the cohort. GISTIC results can be downloaded directly from 
Broad Firehose:

```r
lastAnalyseDate <- getFirehoseAnalyzeDates(1)
gistic <- getFirehoseData(
  dataset = "SARC", # Example for TCGA Soft Tissue Sarcoma cohort
  gistic2_Date = lastAnalyseDate,
  GISTIC = TRUE
)

# get GISTIC results
gistic_allbygene <- getData(
  gistic,
  type = "GISTIC", 
  platform = "AllByGene"
)

gistic_thresholedbygene <- getData(
  gistic,
  type = "GISTIC", 
  platform = "ThresholdedByGene"
)
# "thresholdedbygene"- provides discrete values (-2 to 2):
# Values: -2 (Deep Del), -1 (Loss), 0 (Diploid), 1 (Gain), 2 (Amp)
```

To investigate how genomic aberrations affect gene expression, the TCGA 
transcriptome profiling data will be used:

```r
query <- GDCquery(
  project = project, 
  data.category = "Transcriptome Profiling", 
  data.type = "Gene Expression Quantification", 
  workflow.type = "STAR - Counts"
) 

GDCdownload(query)
data_se <- GDCprepare(query)
```

Instead of raw read counts, we will be using Transcripts Per Million (TPM) 
values as they are normalized for gene length and library size and 
make the expression levels comparable across different patient samples

```r
# Extract TPM assay
# Rows are genes, columns are patient barcodes
tpm_matrix <- assay(data_se, "tpm_unstrand")

# Access clinical metadata for the samples
sample_metadata <- colData(data_se)
```


### Literature 

----------


* The ICGC/TCGA Pan-Cancer Analysis of Whole Genomes Consortium. Pan-cancer 
analysis of whole genomes.
[Nature 578, 82–93 (2020).](https://doi.org/10.1038/s41586-020-1969-6) 
* Horak, Peter, et al. "Comprehensive genomic and transcriptomic analysis for 
guiding therapeutic decisions in patients with rare cancers." 
[Cancer discovery 11.11 (2021).](https://doi.org/10.1158/2159-8290.CD-21-0126) 
* Mermel, Craig H., et al. "GISTIC2. 0 facilitates sensitive and confident 
localization of the targets of focal somatic copy-number alteration in human 
cancers." 
[Genome biology 12.4 (2011).](https://doi.org/10.1186/gb-2011-12-4-r41)



How to structure your project

-----------------------------

### Project proposal

You first task will we to define a **project proposal**, which should include
-   summary of literature on this dataset
-   questions you want to address
-   first insights into the project data (what kind of data?) 
-   approximate timetable

You will present this project proposal together with a literature review on the 
subject 3 week after the beginning of the semester (10 minute presentation + 5 
minutes discussion).


### Project

You project **MUST** contain the following elements:
- **descriptive statistics** about the datasets
- **graphical representations**
- **statistical tests** (t-test, proportion tests etc)
- **integration of various data layers**, i.e. mutation data from DNA and gene 
expression data from RNA

#### Data cleanup

You will be analyzing multiple data sets together. It is essential that you 
explore each dataset and clean it. Cleaning can refer to many things:
-   Making sure that data is in the correct format, for example, numbers should 
be encoded as numeric and not as characters. Categorical variables should be 
factors etc.
-   Re-ordering rows/columns in meaningful and useful ways

#### Data exploration

Now that you have cleaned data, explore your data to understand its
structure. Perform basic exploratory data analysis.
-   Look at the distribution of the overall data, specific samples or features.
-   Visualize the data distribution
-   Visualize the inter-dependencies (e.g. correlations) among specific 
samples/features of interest
-   Check some of your hypothesis like - is something high/low between two 
conditions etc.

#### Data modelling

Investigate how genomic alterations affect the gene expression of affected 
genes.

