## DCHS - Objective 2 PTSD sensitivity: setup (4) and the three models (4a-4c); run after obj2_DCHS_EWAS.R
## Women with PTSD data (trauma_ptsd_broad, trauma_ptsd_strict; data dictionary 27AUG2026), probable PTSD = code 2.
## Specifications on this same sample: base, + PTSD (broad), + PTSD (strict), each with its own 5 SVs.
## Memory: ~8 GB. Runtime ~15 min.

rm(list = ls())
gc()

invisible(lapply(c("CpGassoc", "data.table", "sva"), library, character.only = TRUE))

cohort      <- "dchs"
results_dir <- "/scratch/brhhay001/DCHS/results"

########################################################################################################
############# 4) Setup: PTSD sample and surrogate variables per specification #########################
########################################################################################################

setup   <- readRDS(file.path(results_dir, paste0("obj2_", cohort, "_setup.rds")))
matched <- readRDS(file.path(results_dir, paste0("obj1_", cohort, "_matched_obs_pred.rds")))
obs     <- matched$obs
pred    <- matched$pred
pheno   <- as.data.frame(matched$pheno_matched)
rm(matched); gc()
stopifnot(identical(pheno$Methylation_ID, colnames(obs)), identical(rownames(obs), rownames(pred)))

pheno$PTSD_broad  <- as.integer(pheno$trauma_ptsd_broad == 2)
pheno$PTSD_strict <- as.integer(pheno$trauma_ptsd_strict == 2)
keep  <- complete.cases(pheno[, c("CT_harm", setup$covariate_cols, "PTSD_broad", "PTSD_strict")])
pheno <- pheno[keep, ]
obs   <- obs[, keep, drop = FALSE]
pred  <- pred[, keep, drop = FALSE]
n     <- nrow(pheno)
exposure <- pheno$CT_harm
tiers <- setup$tiers
cat("PTSD analytic N:", n, "\n")

crosstab <- rbindlist(lapply(c("PTSD_broad", "PTSD_strict"), function(v) {
  tb <- table(CT_harm = exposure, PTSD = pheno[[v]])
  data.table(ptsd_definition = v, n_samples = n,
             unexposed_no_ptsd = tb["0", "0"], unexposed_ptsd = tb["0", "1"],
             exposed_no_ptsd = tb["1", "0"], exposed_ptsd = tb["1", "1"], fisher_p = fisher.test(tb)$p.value)
}))
print(crosstab)
fwrite(crosstab, file.path(results_dir, paste0("obj2_", cohort, "_ptsd_crosstab.csv")))

specs <- list(base = setup$covariate_cols,
              ptsd_broad = c(setup$covariate_cols, "PTSD_broad"),
              ptsd_strict = c(setup$covariate_cols, "PTSD_strict"))
top  <- order(-apply(obs, 1, var))[1:min(20000, nrow(obs))]
M_sv <- log2(obs[top, ] / (1 - obs[top, ]))
covar <- lapply(specs, function(cv) {
  mod  <- model.matrix(~ CT_harm + ., data = pheno[, c("CT_harm", cv)])
  mod0 <- model.matrix(~ ., data = pheno[, cv, drop = FALSE])
  sv   <- sva(M_sv, mod, mod0, n.sv = setup$n_sv)$sv
  colnames(sv) <- paste0("SV", seq_len(setup$n_sv))
  data.frame(pheno[, cv], sv, row.names = pheno$Methylation_ID)
})
rm(M_sv); gc()

lambda <- function(p) median(qchisq(p, 1, lower.tail = FALSE), na.rm = TRUE) / qchisq(0.5, 1)

## fits[[spec]] is a data.table of CpG, beta, se, p; returns tier summaries and the comparison with base
summarise_specs <- function(fits, model) {
  for (s in names(fits)) fwrite(fits[[s]], file.path(results_dir, paste0("obj2_", cohort, "_ptsd_", model, "_", s, "_all.csv")))
  summ <- rbindlist(lapply(names(fits), function(s) rbindlist(lapply(names(tiers), function(tr) {
    d <- fits[[s]][CpG %in% tiers[[tr]]]
    data.table(model = model, spec = s, cpg_set = tr, n_samples = n, n_cpgs = nrow(d), lambda = lambda(d$p),
               p_0.05 = sum(d$p < 0.05, na.rm = TRUE), fdr_0.05 = sum(p.adjust(d$p, "BH") < 0.05, na.rm = TRUE),
               p_1e5 = sum(d$p < 1e-5, na.rm = TRUE), min_p = min(d$p, na.rm = TRUE))
  }))))
  cmp <- rbindlist(lapply(c("ptsd_broad", "ptsd_strict"), function(s) rbindlist(lapply(names(tiers), function(tr) {
    d <- merge(fits$base, fits[[s]], by = "CpG", suffixes = c("_base", "_ptsd"))[CpG %in% tiers[[tr]]]
    data.table(model = model, spec = s, cpg_set = tr, cor_beta_vs_base = cor(d$beta_base, d$beta_ptsd, use = "complete.obs"),
               median_abs_pct_change_beta = 100 * median(abs(d$beta_ptsd - d$beta_base) / abs(d$beta_base), na.rm = TRUE))
  }))))
  list(summary = summ, comparison = cmp)
}

cpgassoc_fit <- function(y, cv) {
  fit <- cpg.assoc(y, exposure, cv, large.data = TRUE)
  data.table(CpG = as.character(fit$results$CPG.Labels), beta = fit$coefficients$effect.size,
             se = fit$coefficients$std.error, p = fit$results$P.value)
}

########################################################################################################
############# 4a) Residual model #######################################################################
########################################################################################################

pred_c <- pred - rowMeans(pred)
obs_c  <- obs  - rowMeans(obs)
resid  <- obs_c - (rowSums(pred_c * obs_c) / rowSums(pred_c^2)) * pred_c
rm(obs_c, pred_c); gc()
out_residual <- summarise_specs(lapply(covar, function(cv) cpgassoc_fit(resid, cv)), "residual")
print(out_residual)
rm(resid); gc()

########################################################################################################
############# 4b) Adjusted model #######################################################################
########################################################################################################

const <- rowSums((pred - rowMeans(pred))^2) == 0
adjusted_fit <- function(cv) {
  X   <- model.matrix(~ ., data = cv)
  Mx  <- diag(n) - X %*% solve(crossprod(X)) %*% t(X)
  e   <- as.vector(Mx %*% exposure)
  Y   <- Mx %*% t(obs)
  P   <- Mx %*% t(pred)
  See <- sum(e^2)
  Sep <- colSums(e * P)
  Spp <- colSums(P^2)
  Sey <- colSums(e * Y)
  Spy <- colSums(P * Y)
  Syy <- colSums(Y^2)
  det <- See * Spp - Sep^2
  b_e <- (Spp * Sey - Sep * Spy) / det
  b_p <- (See * Spy - Sep * Sey) / det
  df  <- n - 2 - ncol(X)
  se  <- sqrt((Syy - b_e * Sey - b_p * Spy) / df * Spp / det)
  b_e[const] <- NA
  se[const]  <- NA
  data.table(CpG = rownames(obs), beta = b_e, se = se, p = 2 * pt(-abs(b_e / se), df))
}
out_adjusted <- summarise_specs(lapply(covar, adjusted_fit), "adjusted")
print(out_adjusted)

########################################################################################################
############# 4c) Delta model ##########################################################################
########################################################################################################

delta_z <- t(scale(t(obs))) - t(scale(t(pred)))
out_delta <- summarise_specs(lapply(covar, function(cv) cpgassoc_fit(delta_z, cv)), "delta")
print(out_delta)
rm(delta_z); gc()

########################################################################################################
############# Summary ##################################################################################
########################################################################################################

fwrite(rbind(out_residual$summary, out_adjusted$summary, out_delta$summary),
       file.path(results_dir, paste0("obj2_", cohort, "_ptsd_summary.csv")))
fwrite(rbind(out_residual$comparison, out_adjusted$comparison, out_delta$comparison),
       file.path(results_dir, paste0("obj2_", cohort, "_ptsd_beta_comparison.csv")))
sessionInfo()
