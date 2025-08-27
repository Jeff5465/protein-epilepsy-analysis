# Local MR analysis 
library(TwoSampleMR)
library(data.table)

# run MR analysis
mr_fun <- function(id_exposures, id_outcomes, p1=5e-8,
                   method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median","mr_weighted_mode"),
                   rm_snps=NULL){
  # 1. read local exposure data
  exposure_data <- read_exposure_data(id_exposures)
  exposure_data <- clump_data(exposure_data, clump_p1 = p1, clump_r2=0.001, clump_kb=10000, pop="EUR")
  # remove some SNPs
  if(!is.null(rm_snps)){
    exposure_data <- subset(exposure_data, !SNP %in% rm_snps)
  }
  # 2. read online IEU outcome data
  outcome_data <- read_outcome_data(id_outcomes, exposure_data$SNP)
  # 3. harmonise data
  harmonise_data <- harmonise_data(exposure_data, outcome_data)
  # 4. run MR analysis
  mr_res <- mr(harmonise_data, method_list = method_list)
  # 5. sensitivity analysis
  het_res <- mr_heterogeneity(harmonise_data)
  ple_res <- mr_pleiotropy_test(harmonise_data)
}

# read local data and run MR
path_to_qtl <- "Iceland_4907_cis_1000.csv"
path_to_outcome <- "Epilepsy.csv"
for(f in list.files(path_to_qtl, full.names = T)){
  mr_fun(f, path_to_outcome) 
}

# SMR analysis
# Use SMR software to run SMR
cmd_exe = "smr.exe"
bfile = "EUR"
gwas_file = "CTSS"
beqtl_file = "beqtl"  # <-- this must be defined
out_file = "res"
thread_num = 24
c <- sprintf("%s --bfile %s --gwas-summary %s --beqtl-summary %s --out %s/smr_whole --thread-num %s",
             cmd_exe, bfile, gwas_file, beqtl_file, out_file, thread_num)
system(c)

# Colocalization analysis
# Use coloc::coloc.abf for colocalization
qtl_file = ""
gwas_file = ""
qtl <- data.table::fread(qtl_file, sep="auto", header = T)
gwas <- data.table::fread(gwas_file, sep="auto", header = T)

dup <- duplicated(qtl$SNP)
if(any(dup)){
  qtl <- qtl[!dup,]
}
dup <- duplicated(gwas$SNP)
if(any(dup)){
  gwas <- gwas[!dup,]
}
if(is.character(qtl$pval)){
  qtl$pval <- gsub("e", "E", qtl$pval)
  qtl$pval <- as.numeric(qtl$pval)
}
if(is.character(gwas$pval)){
  gwas$pval <- gsub("e", "E", gwas$pval)
  gwas$pval <- as.numeric(gwas$pval)
}
qtl <- subset(qtl, pval > 0)
gwas <- subset(gwas, pval > 0)
commonsnps <- qtl$SNP[qtl$SNP %in% gwas$SNP]
qtl <- qtl[qtl$SNP %in% commonsnps, ] %>% dplyr::arrange(SNP)
gwas <- gwas[gwas$SNP %in% commonsnps, ] %>% dplyr::arrange(SNP)

input <- merge(qtl, gwas, by="SNP", all=FALSE, suffixes=c("_1","_2"), sort=F)

type1 <- "quant"

if(!all(is.na(qtl$type))){
  type1 <- qtl$type[1]
}
if(exists("qtl_type") && !is.null(qtl_type)){
  type1 <- qtl_type
}

type2 <- "cc"

if(!all(is.na(gwas$type))){
  type2 <- gwas$type[1]
}
if(exists("gwas_type") && !is.null(gwas_type)){
  type2 <- gwas_type
}

if(!exists("qtl_S") || is.null(qtl_S)){
  qtl_S <- qtl$s
}
if(!exists("gwas_S") || is.null(gwas_S)){
  gwas_S <- gwas$s
}
if("N" %in% colnames(qtl) && !all(is.na(qtl$N))){
  qtl_samplesize <- qtl$N[1]
}
if(type1 == "cc"){
  dataset1 <- list(pvalues=input$pval_1,
                   type=type1, s=qtl_S[1],
                   N=qtl_samplesize, MAF=input$maf_1,
                   snp=input$SNP)
}else{
  dataset1 <- list(pvalues=input$pval_1,
                   type=type1, N=qtl_samplesize, MAF=input$maf_1, snp=input$SNP)
}

if("N" %in% colnames(gwas) && !all(is.na(gwas$N))){
  gwas_samplesize <- gwas$N[1]
}

if(type2 == "cc"){
  dataset2 <- list(pvalues=input$pval_2, type=type2,
                   s=gwas_S[1], N=gwas_samplesize,MAF=input$maf_2,
                   snp=input$SNP)
}else{
  dataset2 <- list(pvalues=input$pval_2, type=type2, N=gwas_samplesize,
                   MAF=input$maf_2, snp=input$SNP)
}
if("position" %in% names(dataset1) && "position" %in% names(dataset2)){
  dataset2$position <- dataset1$position
}
file_aa = paste0(tools::file_path_sans_ext(basename(qtl_file)), "_", tools::file_path_sans_ext(basename(gwas_file)))

coloc_res <- coloc::coloc.abf(dataset1,
                              dataset2)
if(!exists("to_dir") || is.null(to_dir)){
  time_str <- format(Sys.time(), "%Y%m%d%H%M%S")
  to_dir <- paste(time_str, "for_coloc_res", sep="_")
}
if(!dir.exists(to_dir)){
  dir.create(to_dir, recursive = TRUE)
}
coloc_res_name <- paste0(to_dir, "/coloc_res_", file_aa, ".csv")

a = as.data.frame(coloc_res$summary)
data.table::fwrite(a, coloc_res_name, row.names = T, col.names = T)

coloc_snp_results <- paste0(to_dir, "/coloc_data_", file_aa, ".csv")

data.table::fwrite(coloc_res$results, coloc_snp_results, row.names = T, col.names = T)
