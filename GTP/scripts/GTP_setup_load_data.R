# =============================================================================
# GTP setup and data loading
# Loads and harmonises the GTP data sources used throughout the thesis:
#   1. Predicted methylation (Understanding Society genotype-prediction panel)
#   2. Phenotype and covariate data, including ancestry proportions
# Observed methylation (ComBat chip/position, no protected variables) is loaded
# directly in GTP_obs_pred_matching.R, as in DCHS.
# =============================================================================

##############################
# SECTION 0 - PACKAGES
##############################

if (!require("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

bioc_packages <- c("minfi", "GEOquery", "R.utils", "ChAMP")
new_bioc <- bioc_packages[!bioc_packages %in% installed.packages()[, "Package"]]
if (length(new_bioc)) BiocManager::install(new_bioc, ask = FALSE)

cran_packages <- c("data.table", "readxl", "dplyr", "stringr", "ggplot2")
new_cran <- cran_packages[!cran_packages %in% installed.packages()[, "Package"]]
if (length(new_cran)) install.packages(new_cran)

invisible(lapply(c(bioc_packages, cran_packages), library, character.only = TRUE))

data_dir    <- "/scratch/brhhay001/GTP/data"
results_dir <- "/scratch/brhhay001/GTP/results"
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

##############################################################################
# SECTION 1 - PREDICTED METHYLATION (Understanding Society panel)
#
# Reading the raw file directly with fread() garbles the FID/IID strings
# from around row 676 onward; the numeric columns are unaffected. Workaround:
# read FID/IID separately via the shell, read the numeric columns on their
# own, then reattach the clean IDs.
##############################################################################

f <- file.path(data_dir, "Pred_USoc_GTP.txt")

pred_ids  <- fread(cmd = paste("cut -f1,2", f), sep = "\t")
pred_vals <- fread(f, drop = 1:2)
stopifnot(nrow(pred_vals) == nrow(pred_ids))
pred <- cbind(pred_ids, pred_vals)

sentrix <- regmatches(pred$FID, regexpr("[0-9]+_R[0-9]{2}C[0-9]{2}", pred$FID))
stopifnot(length(sentrix) == nrow(pred), anyDuplicated(sentrix) == 0)

pred_mat <- as.matrix(pred[, !c("FID", "IID")])
rownames(pred_mat) <- sentrix
rm(pred); gc()

pred_meth <- t(pred_mat)   # CpG x sample, same orientation as obs_meth
rm(pred_mat); gc()

save(pred_meth, file = file.path(data_dir, "GTP_USoc_pred_meth.RData"))

# Sample/CpG matching against observed methylation is done separately in
# GTP_obs_pred_matching.R (loads the combat_CP observed betas, GTP_USoc_pred_meth.RData
# and GTP_IDs.csv; writes results/obj1_gtp_matched_obs_pred.rds).

##############################################################################
# SECTION 2 - PHENOTYPE AND ANCESTRY DATA
##############################################################################

## ---- 2.1 load (read-only; data/ is never modified in place) ----

load(file.path(data_dir, "GTP_phenotype.Rdata"))                       # -> GTP_pheno
## CT_harm is the GTP provider variable Childabphyssexemot_ctq_01modandsev (1 = moderate-to-severe on at least one of the
## CTQ physical, sexual or emotional abuse subscales), renamed CT_harm in GTP_phenotype.Rdata
linker <- fread(file.path(data_dir, "GTP_IDs.csv"), sep = ";")         # sid, EPIC_795, GWAS_withDuplicates
ancestry <- as.data.table(
  read_excel(file.path(data_dir, "GTP_maternal_ancestry_props_all.xlsx"))
)                                                                       # FID, IID, PC1-5, continental proportions

## ---- 2.2 QC on the live objects before any merge ----

stopifnot(
  "GTP_pheno missing Methylation_ID"       = "Methylation_ID" %in% colnames(GTP_pheno),
  "GTP_pheno has duplicate Methylation_ID" = !any(duplicated(GTP_pheno$Methylation_ID)),
  "linker missing EPIC_795"                = "EPIC_795" %in% colnames(linker),
  "linker missing GWAS_withDuplicates"     = "GWAS_withDuplicates" %in% colnames(linker),
  "linker has duplicate EPIC_795"          = !any(duplicated(linker$EPIC_795)),
  "ancestry missing FID"                   = "FID" %in% colnames(ancestry),
  "ancestry has duplicate FID"             = !any(duplicated(ancestry$FID))
)

## ---- 2.3 ID chain: Methylation_ID -> linker$EPIC_795 -> linker$GWAS_withDuplicates -> ancestry$FID ----

link1 <- linker[match(GTP_pheno$Methylation_ID, EPIC_795)]
n_step1 <- sum(!is.na(link1$EPIC_795))
cat("Step 1 (Methylation_ID -> EPIC_795):", n_step1, "of", nrow(GTP_pheno), "matched\n")

anc_matched <- ancestry[match(link1$GWAS_withDuplicates, FID)]
n_step2 <- sum(!is.na(anc_matched$FID))
cat("Step 2 (GWAS_withDuplicates -> ancestry FID):", n_step2, "of", nrow(GTP_pheno), "matched\n")

n_no_geno_id <- sum(is.na(link1$GWAS_withDuplicates))
n_has_geno_no_anc <- sum(!is.na(link1$GWAS_withDuplicates) & is.na(anc_matched$FID))
cat("  unmatched with no genotype ID in GTP_IDs.csv at all:", n_no_geno_id, "\n")
cat("  unmatched with a genotype ID but no ancestry-file match:", n_has_geno_no_anc, "\n")

## ---- 2.4  PC1-5 with the ancestry to GTP_pheno file ----

anc_cols <- anc_matched[, .(
  PC1, PC2, PC3, PC4, PC5,
  europe, oceania, africa, americas, cs_asia, e_asia
)]

GTP_pheno <- cbind(GTP_pheno[, setdiff(names(GTP_pheno), names(anc_cols))], anc_cols)

cat("\nFinal GTP_pheno:", nrow(GTP_pheno), "rows x", ncol(GTP_pheno), "cols\n")
cat("Rows with ancestry data:", sum(!is.na(GTP_pheno$PC1)), "\n")
cat("Rows missing ancestry data:", sum(is.na(GTP_pheno$PC1)), "\n")

save(GTP_pheno, file = file.path(data_dir, "GTP_phenotype.Rdata"))
