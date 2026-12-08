# =============================================================================
# DCHS setup and data loading
#
# Loads and harmonises the three DCHS data sources used throughout the thesis:
#   1. Observed methylation (Illumina EPIC array, cross-reactive probes removed)
#   2. Predicted methylation (Understanding Society genotype-prediction panel,
#      two genotyping sub-cohorts merged)
#   3. Phenotype and covariate data, including CT_harm derivation and
#      ancestry proportions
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

cran_packages <- c("data.table", "readr", "readxl", "dplyr", "tibble", "stringr", "ggplot2", "irr")
new_cran <- cran_packages[!cran_packages %in% installed.packages()[, "Package"]]
if (length(new_cran)) install.packages(new_cran)

invisible(lapply(c(bioc_packages, cran_packages), library, character.only = TRUE))

data_dir <- "/scratch/brhhay001/DCHS/data"

##############################################################################
# SECTION 1 - OBSERVED METHYLATION
##############################################################################

obs_meth <- read_csv(file.path(data_dir, "DCHS_noob_qcd_crossReactiveProbesRemoved.csv"))

obs_meth <- as.data.frame(obs_meth)
rownames(obs_meth) <- obs_meth[[1]]
obs_meth[[1]] <- NULL
obs_meth <- as.matrix(obs_meth)

save(obs_meth, file = file.path(data_dir, "DCHS_obs_meth.Rdata"))

##############################################################################
# SECTION 2 - PREDICTED METHYLATION (Understanding Society panel)

# Two genotyping sub-cohorts (SC1, SC2) are loaded, each linked to the
# observed-methylation Barcode via its own linker file, then merged on their
# common CpG set.
##############################################################################

## ---- 2.1 load the two sub-cohort prediction files and the linker files ----

pred_meth1 <- fread(file.path(data_dir, "Pred_USoc_DCHS_SC1.txt"))
pred_meth2 <- fread(file.path(data_dir, "Pred_USoc_DCHS_SC2.txt"))
linker1 <- fread(file.path(data_dir, "Drakenstein_mothers_EPIC_noDup_samplesheet_IDs.csv"))
linker2 <- read.csv(file.path(data_dir, "DCHS_maternal_genotype_IDs.csv"))

## ---- 2.2 build a single linker keyed by Barcode ----

linker1 <- linker1[, c("Barcode", "Methylation_ID")]
linker2 <- linker2[linker2$Barcode %in% linker1$Barcode, ]
setdiff(linker1$Barcode, linker2$Barcode)   # IDs present in linker1 but missing from linker2

linker <- merge(linker1, linker2, by = "Barcode", all = FALSE)
linker <- linker %>% select(-Chip, -birth_cohort_incl, -IID)

## ---- 2.3 sub-cohort 1: extract barcode from predicted FID, map to Methylation_ID ----

pred_meth1 <- pred_meth1 %>%
  dplyr::mutate(FID = sub("_[0-9]+$", "", FID)) %>%
  dplyr::select(-IID)

Methylation_ID <- linker$Methylation_ID[match(pred_meth1$FID, linker$FID)]
pred_meth1 <- pred_meth1[!is.na(Methylation_ID), ]
Methylation_ID <- linker$Methylation_ID[match(pred_meth1$FID, linker$FID)]
pred_meth1$FID <- Methylation_ID

## ---- 2.4 sub-cohort 2: same mapping, different barcode extraction pattern ----

pred_meth2 <- pred_meth2 %>%
  dplyr::mutate(FID = sub("(\\*\\d+)_.*", "\\1", FID)) %>%
  dplyr::select(-IID)

Methylation_ID <- linker$Methylation_ID[match(pred_meth2$FID, linker$FID)]
pred_meth2 <- pred_meth2[!is.na(Methylation_ID), ]
Methylation_ID <- linker$Methylation_ID[match(pred_meth2$FID, linker$FID)]
pred_meth2$FID <- Methylation_ID

## ---- 2.5 merge sub-cohorts on common CpGs, transpose to CpG x sample ----

common_cpgs <- intersect(names(pred_meth1), names(pred_meth2))
pred_meth <- rbind(pred_meth1[, common_cpgs], pred_meth2[, common_cpgs])

rownames(pred_meth) <- pred_meth[[1]]
pred_meth[[1]] <- NULL
pred_meth <- t(pred_meth)   # CpG x sample, same orientation as obs_meth

save(pred_meth, file = file.path(data_dir, "DCHS_pred_meth.Rdata"))

##############################################################################
# SECTION 3 - PHENOTYPE, CT_HARM, AND ANCESTRY DATA
##############################################################################

## ---- 3.1 load phenotype sources and restrict to the methylation-matched sample ----

DCHS_pheno_1 <- read.csv(file.path(data_dir, "Haymanot_data_27AUG2026.csv"))
DCHS_pheno_2 <- read_excel(file.path(data_dir, "maternal_epigentic_IDs.xlsx"))

DCHS_pheno_3 <- DCHS_pheno_1[DCHS_pheno_1$pid_child %in% DCHS_pheno_2$pid_child, ]

DCHS_pheno_3 <- DCHS_pheno_3 %>%
  left_join(DCHS_pheno_2 %>% select(pid_child, Barcode), by = "pid_child")

## ---- 3.2 attach the methylation ID ----

DCHS_pheno_4 <- fread(file.path(data_dir, "Drakenstein_mothers_EPIC_noDup_samplesheet_IDs.csv"))

DCHS_pheno_3 <- DCHS_pheno_3 %>%
  left_join(DCHS_pheno_4 %>% select(Barcode, Methylation_ID), by = "Barcode")

## ---- 3.3 derive CT_harm (28-item CTQ; moderate-to-severe in >=1 subscale) ----

DCHS_pheno <- DCHS_pheno_3 %>%
  mutate(CT_harm = ifelse(
    CTQ_sexualAbuse >= 8 | CTQ_physicalAbuse >= 10 | CTQ_emotionalAbuse >= 13,
    1, 0
  ))

DCHS_pheno <- DCHS_pheno %>% select(CT_harm, everything())
DCHS_pheno <- DCHS_pheno %>% select(Methylation_ID, everything())

## ---- 3.4 attach ancestry proportions (PC1-PC5 + 6 continental proportions) ----

DCHS_pheno_5 <- fread(file.path(data_dir, "DCHS_maternal_ancestry_props_all.csv"))

# DCHS_pheno_5's own Barcode column was unreliable; rebuild FID and Barcode
# from linker2 via IID instead.
DCHS_pheno_5$FID <- linker2$FID[match(DCHS_pheno_5$IID, linker2$IID)]
DCHS_pheno_5$Barcode <- linker2$Barcode[match(DCHS_pheno_5$IID, linker2$IID)]

DCHS_pheno <- DCHS_pheno %>%
  dplyr::select(
    Methylation_ID, CT_harm, maternal_age_enr, maternal_height_anc,
    maternal_weight_anc, trauma_ptsd_broad, trauma_ptsd_strict,
    MINI_trauma_exposure_ANC, MINI_PTSD_ANC, Barcode
  )

names(DCHS_pheno)[3] <- "Age"

DCHS_pheno <- DCHS_pheno %>%
  dplyr::left_join(
    DCHS_pheno_5 %>% dplyr::select(
      PC1, PC2, PC3, PC4, PC5,
      europe, oceania, africa, americas, cs_asia, e_asia,
      Barcode
    ),
    by = "Barcode"
  )

save(DCHS_pheno, file = file.path(data_dir, "DCHS_phenotype.Rdata"))
