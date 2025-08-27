# Local MR, SMR, and Colocalization Analysis

This repository provides R scripts for performing Mendelian Randomization (MR) analysis using local data, Summary-data-based Mendelian Randomization (SMR) via external software, and colocalization analysis using the `coloc` package.

## Overview

* **Local MR Analysis**: Uses the `TwoSampleMR` package to conduct two-sample MR on local exposure data (e.g., QTL) and outcome data (e.g., GWAS summaries).
* **SMR Analysis**: Executes the SMR tool via command-line for integrating eQTL and GWAS data.
* **Colocalization Analysis**: Applies `coloc::coloc.abf` to assess if QTL and GWAS signals share a common causal variant.

## Dependencies

* R packages: `TwoSampleMR`, `data.table`, `dplyr`, `coloc`
* External tool: SMR software (e.g., `smr.exe`)
* Reference files: EUR bfile for SMR (e.g., PLINK format)

## Usage

### 1. Local MR Analysis

Define paths to exposure (QTL) and outcome files, then run:

```r
path_to_qtl <- "Iceland_4907_cis_1000.csv"  # Example QTL file
path_to_outcome <- "Epilepsy.csv"          # Example GWAS outcome

# Custom MR function
mr_fun <- function(id_exposures, id_outcomes, p1=5e-8, method_list=c("mr_ivw", "mr_egger_regression", "mr_weighted_median", "mr_weighted_mode"), rm_snps=NULL) {
  # Steps: Read exposure, clump SNPs, read outcome, harmonize, run MR, heterogeneity, and pleiotropy tests
  # ...
}

# Loop over QTL files
for(f in list.files(path_to_qtl, full.names=TRUE)) {
  mr_fun(f, path_to_outcome)
}
```

### 2. SMR Analysis

Set paths and execute via system call:

```r
cmd_exe <- "smr.exe"
bfile <- "EUR"              # PLINK bfile
gwas_file <- "CTSS"         # GWAS summary
beqtl_file <- "beqtl"       # eQTL summary (define appropriately)
out_file <- "res"
thread_num <- 24

c <- sprintf("%s --bfile %s --gwas-summary %s --beqtl-summary %s --out %s/smr_whole --thread-num %s",
             cmd_exe, bfile, gwas_file, beqtl_file, out_file, thread_num)
system(c)
```

### 3. Colocalization Analysis

Load QTL and GWAS files, process data, and run:

```r
qtl_file <- ""  # Path to QTL file
gwas_file <- "" # Path to GWAS file

# Read and preprocess data (handle duplicates, p-values, common SNPs)
# ...

# Define datasets for coloc
dataset1 <- list(...)  # QTL dataset
dataset2 <- list(...)  # GWAS dataset

# Run colocalization
coloc_res <- coloc::coloc.abf(dataset1, dataset2)

# Save results
# Output to CSV files in a timestamped directory
```

## Notes

* Ensure input files have required columns (e.g., SNP, pval, maf, N).
* Customize types (e.g., "quant" for QTL, "cc" for case-control GWAS).
* Results are saved as CSVs for colocalization; MR outputs are in-memory (extend for saving if needed).

For questions, refer to package docs: [TwoSampleMR](https://mrcieu.github.io/TwoSampleMR/), [SMR](https://yanglab.westlake.edu.cn/software/smr/), [coloc](https://cran.r-project.org/web/packages/coloc/).
