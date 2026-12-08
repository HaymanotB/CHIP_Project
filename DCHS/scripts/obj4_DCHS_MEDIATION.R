## DCHS - Objective 4 (exploratory): does DNA methylation mediate the effect of childhood trauma (CT_harm) on
## maternal BMI at antenatal enrolment?
## Primary: the 10 top-ranked DCHS CpGs of the Objective 2 primary model (r >= 0.5 panel), residual methylation.
## Literature CpGs (observed methylation, ComBat-adjusted as in Objective 2), each judged on the path its source reported:
##   adversity: Lussier et al. 2023, Table 1 (CT_harm -> CpG)
##   bmi:       Demerath et al. 2015, Table 4S, CpGs replicated in blood (CpG -> BMI)
##   mediator:  Opsasnick et al. 2024 Table S4, Chu et al. 2018 Table 3, Houtepen et al. 2016 KITLG (ACME)
## Single-mediator causal mediation (mediation package, nonparametric bootstrap); FDR (BH) within each set.
## Covariates as in Objective 2: Age, PC1-5, five cell types, five SVs.
## Memory: ~8 GB. Runtime ~45 min with 8 cores.

rm(list = ls())
gc()

invisible(lapply(c("data.table", "readxl", "mediation", "parallel"), library, character.only = TRUE))

cohort      <- "dchs"
data_dir    <- "/scratch/brhhay001/DCHS/data"
results_dir <- "/scratch/brhhay001/DCHS/results"
meta_dir    <- "/scratch/brhhay001/META/data"
n_boot      <- 5000
n_cores     <- 8

########################################################################################################
############# 1) Setup: outcome, mediators and covariates ##############################################
########################################################################################################

setup   <- readRDS(file.path(results_dir, paste0("obj2_", cohort, "_setup.rds")))
matched <- readRDS(file.path(results_dir, paste0("obj1_", cohort, "_matched_obs_pred.rds")))

## residual methylation as in the Objective 2 primary model, in percentage points
top10  <- fread(file.path(results_dir, paste0("obj2_", cohort, "_residual_r0.5.csv")))[order(p)][1:10, CpG]
pred_c <- matched$pred[top10, setup$ids] - rowMeans(matched$pred[top10, setup$ids])
obs_c  <- matched$obs[top10, setup$ids] - rowMeans(matched$obs[top10, setup$ids])
resid  <- 100 * (obs_c - (rowSums(pred_c * obs_c) / rowSums(pred_c^2)) * pred_c)
rm(matched, pred_c, obs_c); gc()

## literature candidates, with the source effect used for the direction check
lit <- rbind(
  fread(file.path(meta_dir, "Lussier2023_Table1_adversity_CpGs.csv"))[
    , .(set = "adversity", source = "Lussier 2023", CpG, source_effect = effect_estimate)],
  fread(file.path(meta_dir, "Demerath2015_TableS4_BMI_CpGs.csv"))[
    replicated_blood == TRUE, .(set = "bmi", source = "Demerath 2015", CpG, source_effect = beta_per_sd_bmi)],
  fread(file.path(meta_dir, "Opsasnick2024_TableS4_stress_BMI_mediator_CpGs.csv"))[
    , .(set = "mediator", source = "Opsasnick 2024", CpG, source_effect = mediation_effect)],
  fread(file.path(meta_dir, "Chu2018_Table3_female_CpGs.csv"))[
    , .(set = "mediator", source = "Chu 2018", CpG, source_effect = indirect_effect)],
  fread(file.path(meta_dir, "Houtepen2016_KITLG_CpG.csv"))[
    , .(set = "mediator", source = "Houtepen 2016", CpG, source_effect = NA_real_)])
stopifnot(!anyDuplicated(lit[, .(set, CpG)]))

load(file.path(data_dir, "DCHS_noob_qcd_crossReactiveProbesRemoved_combat_CP.Rdata"))  # beta
stopifnot(all(setup$ids %in% colnames(beta)))
lit[, in_observed := CpG %in% rownames(beta)]
obs <- 100 * as.matrix(beta[lit[in_observed == TRUE, unique(CpG)], setup$ids])
rm(beta); gc()
fwrite(lit, file.path(results_dir, paste0("obj4_", cohort, "_literature_candidates.csv")))
print(lit[, .(n_source = .N, n_observed = sum(in_observed)), by = .(set, source)])

## antenatal height and weight from the cohort data file
pp    <- fread(file.path(data_dir, "Haymanot_data_27AUG2026.csv"))
ids   <- as.data.table(read_excel(file.path(data_dir, "maternal_epigentic_IDs.xlsx")))[, .(pid_child, Barcode)]
sheet <- fread(file.path(data_dir, "Drakenstein_mothers_EPIC_noDup_samplesheet_IDs.csv"))[, .(Barcode, Methylation_ID)]
pp    <- merge(merge(pp, ids, by = "pid_child"), sheet, by = "Barcode")[match(setup$ids, Methylation_ID)]
stopifnot(identical(pp$Methylation_ID, setup$ids))

base <- data.frame(Y = pp$maternal_weight_anc / (pp$maternal_height_anc / 100)^2,
                   CT_harm = setup$exposure, setup$covar, check.names = FALSE)
covs <- colnames(setup$covar)
fwrite(as.data.table(base)[, .(n = sum(!is.na(Y)), mean_bmi = mean(Y, na.rm = TRUE)), by = CT_harm],
       file.path(results_dir, paste0("obj4_", cohort, "_bmi_by_exposure.csv")))

########################################################################################################
############# 2) Total effect of CT_harm on BMI ########################################################
########################################################################################################

s <- summary(lm(reformulate(c("CT_harm", covs), "Y"), data = base))$coefficients["CT_harm", ]
total <- data.table(n = sum(!is.na(base$Y)), estimate = s[1], se = s[2], p = s[4])
print(total)
fwrite(total, file.path(results_dir, paste0("obj4_", cohort, "_total_effect_bmi.csv")))

########################################################################################################
############# 3) Single-mediator analyses ##############################################################
########################################################################################################

mediate_one <- function(m) {
  d <- na.omit(cbind(base, M = m))
  fit_m <- lm(reformulate(c("CT_harm", covs), "M"), data = d)
  fit_y <- lm(reformulate(c("M", "CT_harm", covs), "Y"), data = d)
  med <- mediate(fit_m, fit_y, treat = "CT_harm", mediator = "M", boot = TRUE, sims = n_boot)
  a <- summary(fit_m)$coefficients["CT_harm", ]
  b <- summary(fit_y)$coefficients["M", ]
  data.table(n = nrow(d), alpha = a[1], alpha_p = a[4], beta = b[1], beta_p = b[4],
             acme = med$d0, acme_lower = med$d0.ci[1], acme_upper = med$d0.ci[2], acme_p = med$d0.p,
             ade = med$z0, ade_p = med$z0.p, total = med$tau.coef, total_p = med$tau.p, prop_mediated = med$n0)
}

## path: the estimate used to judge the set (alpha = CT_harm -> CpG, beta = CpG -> BMI, acme = indirect effect)
run_set <- function(m, label, path, info = NULL, cores = 1) {
  set.seed(2026)
  res <- rbindlist(mclapply(rownames(m), function(cg) data.table(CpG = cg, mediate_one(m[cg, ])), mc.cores = cores))
  res[, `:=`(path_est = get(path), path_p = get(paste0(path, "_p")))]
  res[, `:=`(path_fdr = p.adjust(path_p, "BH"), acme_fdr = p.adjust(acme_p, "BH"))]
  sign_test <- data.table(n_signed = NA_integer_, n_concordant = NA_integer_, sign_p = NA_real_)
  if (!is.null(info)) {
    res <- merge(info, res, by = "CpG")
    res[, concordant := sign(path_est) == sign(source_effect)]
    k <- res[!is.na(concordant), .(n_signed = .N, n_concordant = sum(concordant))]
    sign_test <- k[, .(n_signed, n_concordant, sign_p = binom.test(n_concordant, n_signed)$p.value)]
  }
  setorder(res, path_p)
  fwrite(res, file.path(results_dir, paste0("obj4_", cohort, "_mediation_", label, "_bmi.csv")))
  cbind(res[, .(mediator_set = label, path, n = n[1], n_cpgs = .N, path_p0.05 = sum(path_p < 0.05),
                path_fdr0.05 = sum(path_fdr < 0.05), acme_p0.05 = sum(acme_p < 0.05), acme_fdr0.05 = sum(acme_fdr < 0.05),
                top_cpg = CpG[1], top_path_est = path_est[1], top_path_p = path_p[1])], sign_test)
}

summary_dt <- run_set(resid, "top10", "acme")

RNGkind("L'Ecuyer-CMRG")
paths <- c(adversity = "alpha", bmi = "beta", mediator = "acme")
for (s in names(paths)) {
  info <- lit[set == s & in_observed == TRUE, .(CpG, source, source_effect)]
  summary_dt <- rbind(summary_dt, run_set(obs[info$CpG, , drop = FALSE], s, paths[[s]], info, n_cores))
}
print(summary_dt)
fwrite(summary_dt, file.path(results_dir, paste0("obj4_", cohort, "_mediation_summary.csv")))
sessionInfo()
