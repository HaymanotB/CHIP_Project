## META - Objective 1 analytic-sample characteristics by CT_harm (Part B Tables 1-2; Part C Tables S1-S3)
## Median (IQR, R quantile type 7) and Mann-Whitney U (wilcox.test, normal approximation with continuity correction).
## Run after obj1_DCHS.R and obj1_GTP.R. Memory: ~8 GB. Runtime ~5 min.

rm(list = ls())
gc()

invisible(lapply(c("data.table", "readxl"), library, character.only = TRUE))

base <- "/scratch/brhhay001"

describe <- function(d, vars, group = "CT_harm") {
  q <- function(x) paste(signif(quantile(x, c(0.5, 0.25, 0.75), na.rm = TRUE, names = FALSE), 6), collapse = ", ")
  rbindlist(lapply(vars, function(v) {
    x <- d[[v]]; g <- d[[group]]
    data.table(variable = v, n = sum(!is.na(x)), n_missing = sum(is.na(x)),
               overall = q(x), unexposed = q(x[g == 0]), exposed = q(x[g == 1]),
               p = wilcox.test(x[g == 0], x[g == 1], exact = FALSE)$p.value)
  }))
}

anc_vars <- c("europe", "oceania", "africa", "americas", "cs_asia", "e_asia", paste0("PC", 1:5))
cell_vars <- c("CD8T", "CD4T", "NK", "Bcell", "Mono", "Neu")

########################################################################################################
############# DCHS (Table 1, S1, S3) ###################################################################
########################################################################################################

ph <- as.data.table(readRDS(file.path(base, "DCHS", "results", "obj1_dchs_matched_obs_pred.rds"))$pheno_matched)
pp <- fread(file.path(base, "DCHS", "data", "Haymanot_data_27AUG2026.csv"))
ids   <- as.data.table(read_excel(file.path(base, "DCHS", "data", "maternal_epigentic_IDs.xlsx")))[, .(pid_child, Barcode)]
sheet <- fread(file.path(base, "DCHS", "data", "Drakenstein_mothers_EPIC_noDup_samplesheet_IDs.csv"))[, .(Barcode, Methylation_ID)]
pp <- merge(merge(pp, ids, by = "pid_child"), sheet, by = "Barcode")
d <- merge(ph[, c("Methylation_ID", "CT_harm", cell_vars, anc_vars), with = FALSE],
           pp[, .(Methylation_ID, maternal_age_enr, maternal_height_anc, maternal_weight_anc, trauma_ptsd_broad,
                  trauma_ptsd_strict, MINI_trauma_exposure_ANC, MINI_PTSD_ANC)], by = "Methylation_ID")
d <- d[!is.na(CT_harm)]
print(table(CT_harm = d$CT_harm))

fwrite(describe(d, c("maternal_age_enr", "maternal_height_anc", "maternal_weight_anc", cell_vars, anc_vars)),
       file.path(base, "DCHS", "results", "obj1_dchs_descriptives.csv"))
ptsd <- rbindlist(lapply(c("trauma_ptsd_broad", "trauma_ptsd_strict", "MINI_trauma_exposure_ANC", "MINI_PTSD_ANC"), function(v) {
  tb <- table(d[[v]])
  data.table(measure = v, n = nrow(d), n_missing = sum(is.na(d[[v]])), values = paste(names(tb), tb, sep = ": ", collapse = "; "))
}))
fwrite(ptsd, file.path(base, "DCHS", "results", "obj1_dchs_ptsd_measures.csv"))

########################################################################################################
############# GTP (Table 2, S2) ########################################################################
########################################################################################################

g <- as.data.table(readRDS(file.path(base, "GTP", "results", "obj1_gtp_matched_obs_pred.rds"))$pheno_matched)
print(table(CT_harm = g$CT_harm))
fwrite(describe(g, c("Age", cell_vars, anc_vars)), file.path(base, "GTP", "results", "obj1_gtp_descriptives.csv"))

sessionInfo()
