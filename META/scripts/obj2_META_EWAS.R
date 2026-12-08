## META - Objective 2 GTP + DCHS EWAS meta-analysis and its power, for the three models (5a-5c)
## Run after obj2_GTP_EWAS.R and obj2_DCHS_EWAS.R. Inverse-variance fixed effect on CpGs analysed in both cohorts;
## Cochran Q and I2. Tiers: r >= 0.5 in both, r >= 0.1 in both, all shared (Objective 1 Pearson r); FDR (BH) per tier.
## Power as in obj2_<cohort>_POWER.R, from the meta-analysis SEs.

rm(list = ls())
gc()

library(data.table)

base    <- "/scratch/brhhay001"
out_dir <- file.path(base, "META", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
thresholds <- c(r0.5 = 0.5, r0.1 = 0.1)

lambda <- function(p) median(qchisq(p, 1, lower.tail = FALSE), na.rm = TRUE) / qchisq(0.5, 1)
mdd <- function(se, alpha) (qnorm(1 - alpha / 2) + qnorm(0.8)) * se
power_at <- function(delta, se, alpha) {
  zc <- qnorm(1 - alpha / 2)
  pnorm(delta / se - zc) + pnorm(-delta / se - zc)
}

read_cohort <- function(coh, model) {
  r  <- fread(file.path(base, coh, "results", paste0("obj2_", tolower(coh), "_", model, "_all.csv")))
  c1 <- fread(file.path(base, coh, "results", paste0("obj1_concordance_", tolower(coh), "_perCpG.csv")))
  merge(r[is.finite(se), .(CpG, beta, se, p, df)], c1[, .(CpG, r = pearson_r)], by = "CpG")
}

## effects: differences to assess, on the model's scale; scale and unit for reporting the MDD
run_meta <- function(model, effects, scale, unit) {
  gtp  <- read_cohort("GTP", model)
  dchs <- read_cohort("DCHS", model)
  m <- merge(gtp, dchs, by = "CpG", suffixes = c("_gtp", "_dchs"))
  m[, `:=`(w_gtp = 1 / se_gtp^2, w_dchs = 1 / se_dchs^2)]
  m[, beta_meta := (w_gtp * beta_gtp + w_dchs * beta_dchs) / (w_gtp + w_dchs)]
  m[, se_meta := 1 / sqrt(w_gtp + w_dchs)]
  m[, z_meta := beta_meta / se_meta]
  m[, p_meta := 2 * pnorm(-abs(z_meta))]
  m[, Q := w_gtp * (beta_gtp - beta_meta)^2 + w_dchs * (beta_dchs - beta_meta)^2]
  m[, p_het := pchisq(Q, 1, lower.tail = FALSE)]
  m[, I2 := pmax(0, (Q - 1) / Q) * 100]
  m[, same_direction := sign(beta_gtp) == sign(beta_dchs)]
  meta_tiers <- c(lapply(thresholds, function(t) m[r_gtp >= t & r_dchs >= t, CpG]), list(all = m$CpG))

  meta_summary <- rbindlist(lapply(names(meta_tiers), function(tr) {
    d <- m[CpG %in% meta_tiers[[tr]]]
    d[, fdr := p.adjust(p_meta, "BH")]
    fwrite(d[order(p_meta)], file.path(out_dir, paste0("obj2_meta_", model, "_", tr, ".csv")))
    data.table(model = model, cpg_set = tr, n_cpgs = nrow(d), lambda_meta = lambda(d$p_meta),
               lambda_gtp = lambda(d$p_gtp), lambda_dchs = lambda(d$p_dchs),
               p_0.05 = sum(d$p_meta < 0.05), fdr_0.05 = sum(d$fdr < 0.05), p_1e5 = sum(d$p_meta < 1e-5),
               p_1.1e7 = sum(d$p_meta < 1.1e-7), min_p = min(d$p_meta), top_cpg = d$CpG[which.min(d$p_meta)],
               pct_same_direction = 100 * mean(d$same_direction),
               n_both_p05 = d[, sum(p_gtp < 0.05 & p_dchs < 0.05)],
               pct_same_direction_both_p05 = 100 * d[p_gtp < 0.05 & p_dchs < 0.05, mean(same_direction)],
               cor_beta = cor(d$beta_gtp, d$beta_dchs), pct_het_p05 = 100 * mean(d$p_het < 0.05))
  }))

  fwrite(meta_summary, file.path(out_dir, paste0("obj2_meta_", model, "_summary.csv")))

  power_summary <- rbindlist(lapply(names(meta_tiers), function(tr) {
    se <- m[CpG %in% meta_tiers[[tr]], se_meta]
    alpha <- 0.05 / length(se)
    d <- mdd(se, alpha) * scale
    out <- data.table(model = model, analysis = "Meta", cpg_set = tr, unit = unit, n_tests = length(se),
                      alpha_bonferroni = alpha, median_se = median(se), median_mdd = median(d),
                      mdd_p10 = quantile(d, 0.1), mdd_p90 = quantile(d, 0.9))
    for (k in names(effects)) out[[paste0("pct_cpgs_80pow_", k)]] <- 100 * mean(power_at(effects[[k]], se, alpha) >= 0.8)
    out
  }))
  fwrite(power_summary, file.path(out_dir, paste0("obj2_meta_power_", model, "_summary.csv")))
  list(meta = meta_summary, power = power_summary)
}

########################################################################################################
############# 5a) Residual model (primary) #############################################################
########################################################################################################

out_residual <- run_meta("residual", effects = c("1pct" = 0.01, "2pct" = 0.02, "5pct" = 0.05),
                         scale = 100, unit = "percentage points of methylation")
print(out_residual)

########################################################################################################
############# 5b) Adjusted model #######################################################################
########################################################################################################

out_adjusted <- run_meta("adjusted", effects = c("1pct" = 0.01, "2pct" = 0.02, "5pct" = 0.05),
                         scale = 100, unit = "percentage points of methylation")
print(out_adjusted)

########################################################################################################
############# 5c) Delta model ##########################################################################
########################################################################################################

out_delta <- run_meta("delta", effects = c("0.2SD" = 0.2, "0.5SD" = 0.5, "0.8SD" = 0.8),
                      scale = 1, unit = "SD of the delta score")
print(out_delta)

########################################################################################################
############# Summary ##################################################################################
########################################################################################################

fwrite(rbind(out_residual$meta, out_adjusted$meta, out_delta$meta), file.path(out_dir, "obj2_meta_summary.csv"))
sessionInfo()
