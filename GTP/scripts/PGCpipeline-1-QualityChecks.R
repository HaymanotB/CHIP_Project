## GTP - PGC pipeline script 1: quality checks on the GSE132203 IDATs
## Adapted from PGCpipeline-1-QualityChecks.R, https://github.com/skatrinli/PGC-PTSD-EWAS-EPIC_QC (commit ba0a7c6)
## Samples: the female analytic cohort in GTP_phenotype.Rdata, matched to GEO IDATs by Sentrix ID.

rm(list = ls())
gc()

cran_packages <- c("data.table", "stringi", "purrr", "svd", "devtools")
new_cran <- cran_packages[!cran_packages %in% installed.packages()[, "Package"]]
if (length(new_cran)) install.packages(new_cran)
if (!requireNamespace("ewastools", quietly = TRUE)) devtools::install_github("hhhh5/ewastools@master")
invisible(lapply(c("ewastools", "data.table", "stringi", "purrr", "svd"), library, character.only = TRUE))

data_dir <- "/scratch/brhhay001/GTP/data"
idat_dir <- file.path(data_dir, "GSE132203_idat")

## ---- phenotype and IDAT paths ----
load(file.path(data_dir, "GTP_phenotype.Rdata"))   # -> GTP_pheno (female analytic cohort)
pheno <- data.table(SampleID = GTP_pheno$Methylation_ID, CT_harm = GTP_pheno$CT_harm, Age = GTP_pheno$Age)
pheno[, `:=`(SentrixID = sub("_.*", "", SampleID), SentrixPosition = sub(".*_", "", SampleID), Sex = "F")]
stopifnot(!anyDuplicated(pheno$SampleID))

stopifnot("IDAT folder not found" = dir.exists(idat_dir))
gz <- list.files(idat_dir, pattern = "\\.idat\\.gz$", recursive = TRUE)
if (length(gz)) stop(length(gz), " IDATs are still gzipped: run gunzip on ", idat_dir, " first")
grn <- list.files(idat_dir, pattern = "_Grn\\.idat$", full.names = TRUE, recursive = TRUE)
stopifnot("no _Grn.idat files found: check the GSE132203_RAW.tar download and extraction" = length(grn) > 0)
idat_id <- regmatches(basename(grn), regexpr("[0-9]+_R[0-9]{2}C[0-9]{2}", basename(grn)))
stopifnot(length(idat_id) == length(grn), !anyDuplicated(idat_id))
basenames <- setNames(sub("_Grn\\.idat$", "", grn), idat_id)
cat("GEO IDAT pairs:", length(grn), "| phenotype samples:", nrow(pheno),
    "| phenotype samples with IDATs:", sum(pheno$SampleID %in% idat_id), "\n")

pheno <- pheno[SampleID %in% idat_id]
stopifnot("no phenotype samples matched an IDAT Sentrix ID" = nrow(pheno) > 0)
pheno[, Basename := basenames[SampleID]]

## ---- Step 1: load IDATs ----
meth <- read_idats(pheno$Basename, quiet = FALSE)
stopifnot(all(basename(pheno$Basename) == meth$meta$sample_id))

## ---- Step 2: Illumina control metrics ----
ctrls <- control_metrics(meth)
pheno$failed <- sample_failure(ctrls)
message("Failed samples: ", sum(pheno$failed))

## ---- Step 3: SNP-probe genotype calls, contamination outliers, duplicated donors ----
beta <- meth %>% detectionP %>% mask(0.01) %>% correct_dye_bias %>% beta_values   # beta_values() replaces dont_normalize() in current ewastools
snps <- meth$manifest[probe_type == "rs", index]
snps <- beta[snps, ]
stopifnot(all(grepl("rs", rownames(snps))))

genotypes <- call_genotypes(snps, learn = FALSE)
pheno$outlier   <- snp_outliers(genotypes)
pheno$outlierYN <- pheno$outlier > -4
pheno$donor_id  <- enumerate_sample_donors(genotypes)
pheno[, n_donor := .N, by = donor_id]
message("SNP outliers (> -4): ", sum(pheno$outlierYN))
message("Samples sharing a donor with another sample: ", sum(pheno$n_donor > 1))
print(pheno[n_donor > 1, .(SampleID, donor_id)])

fwrite(pheno, file.path(data_dir, "GTP_Pheno_QC.csv"))
sessionInfo()
