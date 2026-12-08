## DCHS - Objective 2 EWAS power for the three models (7a-7c); run after obj2_DCHS_EWAS.R
## Minimum detectable difference (MDD) at 80% power from each CpG's own SE, at a Bonferroni alpha for the tier tested.
## Effects: percentage points of methylation for the residual and adjusted models, SD units for the delta model.

rm(list = ls())
gc()

library(data.table)

cohort      <- "dchs"
results_dir <- "/scratch/brhhay001/DCHS/results"

tiers <- readRDS(file.path(results_dir, paste0("obj2_", cohort, "_setup.rds")))$tiers

mdd <- function(se, df, alpha) (qt(1 - alpha / 2, df) + qt(0.8, df)) * se
power_at <- function(delta, se, df, alpha) {
  tc <- qt(1 - alpha / 2, df)
  pt(delta / se - tc, df) + pt(-delta / se - tc, df)
}

## effects: differences to assess, on the model's scale; scale and unit for reporting the MDD
run_power <- function(model, effects, scale, unit) {
  res <- fread(file.path(results_dir, paste0("obj2_", cohort, "_", model, "_all.csv")))[is.finite(se)]
  out <- rbindlist(lapply(names(tiers), function(tr) {
    d <- res[CpG %in% tiers[[tr]]]
    alpha <- 0.05 / nrow(d)
    mdd_d <- mdd(d$se, d$df[1], alpha) * scale
    o <- data.table(cohort = cohort, model = model, cpg_set = tr, unit = unit, n_tests = nrow(d), df = d$df[1],
                    alpha_bonferroni = alpha, median_se = median(d$se), median_mdd = median(mdd_d),
                    mdd_p10 = quantile(mdd_d, 0.1), mdd_p90 = quantile(mdd_d, 0.9))
    for (k in names(effects)) o[[paste0("pct_cpgs_80pow_", k)]] <- 100 * mean(power_at(effects[[k]], d$se, d$df[1], alpha) >= 0.8)
    o
  }))
  fwrite(out, file.path(results_dir, paste0("obj2_", cohort, "_power_", model, "_summary.csv")))
  out
}

########################################################################################################
############# 7a) Residual model (primary) #############################################################
########################################################################################################

pw_residual <- run_power("residual", effects = c("1pct" = 0.01, "2pct" = 0.02, "5pct" = 0.05),
                         scale = 100, unit = "percentage points of methylation")
print(pw_residual)

########################################################################################################
############# 7b) Adjusted model #######################################################################
########################################################################################################

pw_adjusted <- run_power("adjusted", effects = c("1pct" = 0.01, "2pct" = 0.02, "5pct" = 0.05),
                         scale = 100, unit = "percentage points of methylation")
print(pw_adjusted)

########################################################################################################
############# 7c) Delta model ##########################################################################
########################################################################################################

pw_delta <- run_power("delta", effects = c("0.2SD" = 0.2, "0.5SD" = 0.5, "0.8SD" = 0.8),
                      scale = 1, unit = "SD of the delta score")
print(pw_delta)
sessionInfo()
