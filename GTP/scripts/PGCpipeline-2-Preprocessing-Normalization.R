## GTP - PGC pipeline script 2: Noob normalisation, QC, cross-reactive probe removal and ComBat
## Parts 1-2 adapted from PGCpipeline-2-Preprocessing-Normalization.R, https://github.com/skatrinli/PGC-PTSD-EWAS-EPIC_QC (commit ba0a7c6)
## Part 3: ComBat for chip and position with no protected variables (mod = NULL). Protecting CT_harm
## inflated the CT_harm EWAS (lambda ~1.7) in both cohorts; see combat_check_GTP.R.
## Parts 1-2 are skipped when the Noob file already exists.
## Memory: request ~64 GB. Runtime ~4-6 h for all parts, ~2-3 h for Part 3 alone.

rm(list = ls())
gc()

if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
bioc_packages <- c("minfi", "IlluminaHumanMethylationEPICmanifest", "IlluminaHumanMethylationEPICanno.ilm10b4.hg19",
                   "sva", "limma", "impute", "BiocParallel")
cran_packages <- c("data.table", "pamr", "CpGassoc")
new_bioc <- bioc_packages[!bioc_packages %in% installed.packages()[, "Package"]]
if (length(new_bioc)) BiocManager::install(new_bioc, ask = FALSE)
new_cran <- cran_packages[!cran_packages %in% installed.packages()[, "Package"]]
if (length(new_cran)) install.packages(new_cran)
invisible(lapply(c(bioc_packages, cran_packages), library, character.only = TRUE))

data_dir <- "/scratch/brhhay001/GTP/data"
setwd(data_dir)

noob_file   <- "GTP_noob_qcd_crossReactiveProbesRemoved.csv"
combat_file <- "GTP_noob_qcd_crossReactiveProbesRemoved_combat_CP.Rdata"
stopifnot(!file.exists(combat_file))

if (!file.exists(noob_file)) {
  
  ########################################################################################################
  ######################## 1) Preprocessing ##############################################################
  ########################################################################################################
  
  pheno <- fread("GTP_Pheno_QC.csv")
  cat("QC phenotype rows:", nrow(pheno), "| failed:", sum(pheno$failed), "| SNP outliers:", sum(pheno$outlierYN),
      "| duplicate donors dropped:", sum(duplicated(pheno$donor_id)), "\n")
  pheno <- pheno[failed == FALSE & outlierYN == FALSE]
  pheno <- pheno[!duplicated(donor_id)]
  
  RGset <- read.metharray(pheno$Basename, verbose = TRUE, force = TRUE)
  stopifnot(identical(colnames(RGset), basename(pheno$Basename)))
  colnames(RGset) <- pheno$SampleID
  
  Mset  <- preprocessNoob(RGset, offset = 15, dyeCorr = TRUE, verbose = TRUE, dyeMethod = "single")
  GMset <- mapToGenome(Mset, mergeManifest = FALSE)
  
  predicted_sex <- getSex(object = GMset, cutoff = -2)
  pheno$predictedSex <- predicted_sex$predictedSex[match(pheno$SampleID, rownames(predicted_sex))]
  pheno$SexMismatch  <- pheno$Sex != pheno$predictedSex
  message("Samples with sex mismatch: ", sum(pheno$SexMismatch))
  
  keep  <- !pheno$SexMismatch
  RGset <- RGset[, keep]
  Mset  <- Mset[, keep]
  rm(GMset); gc()
  
  pval    <- detectionP(RGset)
  beta    <- getBeta(Mset)
  signalA <- getUnmeth(Mset)
  signalB <- getMeth(Mset)
  
  # Save preprocessed pval, beta, methylated and unmethylated signal files
  save(pval, beta, signalA, signalB, file = "IntermediaryFiles.RData")
  
  # Save the new phenotype file with flagged sex mismatches
  write.csv(pheno, file = "Pheno_QC.csv", row.names = F)
  
  rm(list = setdiff(ls(), c("data_dir", "noob_file", "combat_file")))
  gc()
  
  ########################################################################################################
  ######################## 2) QC with CpGassoc ###########################################################
  ########################################################################################################
  
  load("IntermediaryFiles.RData")
  
  beta.new <- cpg.qc(beta, signalA, signalB, pval, p.cutoff = .01, cpg.miss = .1, sample.miss = .1)
  
  ## Remove cross reactive probes (McCartney et al. 2016; cross.csv from the pipeline package)
  cross <- read.csv("cross.csv", stringsAsFactors = FALSE, header = TRUE)
  cross <- cross[, 1]
  beta.new <- beta.new[!(row.names(beta.new) %in% cross), ]
  stopifnot(all(!cross %in% rownames(beta.new)))
  
  write.csv(beta.new, file = noob_file, quote = FALSE, row.names = TRUE)
}

########################################################################################################
############# 3) ComBAT normalization to adjust for batch effects (chip and array position) ############
########################################################################################################

rm(list = setdiff(ls(), c("data_dir", "noob_file", "combat_file")))
gc()

beta <- fread(noob_file, data.table = F) # cpgs x samples
row.names(beta) <- beta$V1
beta <- beta[, -1]

# remove missing values
complete_cpgs <- rowSums(is.na(beta)) == 0
beta <- beta[complete_cpgs, ]
sum(is.na(beta)) # it should be = 0

phen <- get(load(file.path(data_dir, "GTP_phenotype.Rdata")))
rownames(phen) <- phen[[1]]

beta <- beta[, colnames(beta) %in% rownames(phen)]
beta <- beta[, order(colnames(beta))]
chip <- substr(names(beta), 1, 12)
position <- substr(names(beta), 14, nchar(names(beta)))
cat("Samples entering ComBat:", ncol(beta), "| CpGs:", nrow(beta), "| chips:", length(unique(chip)),
    "| single-sample chips:", sum(table(chip) == 1), "\n")

## ComBAT does not handle NAs, so we have to impute NAs in the methylation beta matrix
beta <- log((beta / (1 - beta)))
beta.imputed <- impute.knn(as.matrix(beta))
beta.imputed <- beta.imputed$data

rm(beta)
gc()

combat_beta <- ComBat(dat = beta.imputed, mod = NULL, batch = chip, BPPARAM = SerialParam())
combat_beta <- ComBat(dat = combat_beta, mod = NULL, batch = position, BPPARAM = SerialParam())

reversbeta <- 1 / (1 + (1 / exp(combat_beta)))

## We need to put NAs back (from the original matrix) to ComBAT adjusted beta matrix
## We don't want to use imputed beta values for missing data

bmiq <- fread(noob_file, data.table = F)
rownames(bmiq) <- bmiq$V1
bmiq <- bmiq[, -1]
bmiq <- bmiq[complete_cpgs, ]

beta <- as.data.frame(reversbeta)

bmiq <- bmiq[, names(bmiq) %in% names(beta)]
bmiq <- bmiq[, order(names(bmiq))]
beta <- beta[, order(names(beta))]
stopifnot(identical(names(bmiq), names(beta)))

beta[is.na(bmiq)] <- NA
beta[beta >= 0.9999998] <- 0.9999999

save(beta, file = combat_file)
# This is the final beta values that you'll use in EWAS
sessionInfo()
