## DCHS - Objective 2 EWAS of CT_harm: setup (1) and the three models (2a-2c)
## Observed methylation: ComBat for chip and position with no protected variables (PGC pipeline script 2, Part 3).
## Covariates: Age, PC1-5, CD8T, CD4T, NK, Bcell, Mono (Neu reference) + 5 SVs (sva, CT_harm protected).
## Tiers from the Objective 1 per-CpG Pearson r, identical in both cohorts: r >= 0.5, r >= 0.1, all.
## Each model is fitted once on all CpGs; FDR (BH) within each tier.
## Memory: ~8 GB. Runtime ~15 min.

rm(list = ls())
gc()

invisible(lapply(c("CpGassoc", "data.table", "sva"), library, character.only = TRUE))

cohort      <- "dchs"
results_dir <- "/scratch/brhhay001/DCHS/results"

########################################################################################################
############# 1) Setup: analytic sample, surrogate variables and concordance tiers ####################
########################################################################################################

matched <- readRDS(file.path(results_dir, paste0("obj1_", cohort, "_matched_obs_pred.rds")))
obs     <- matched$obs
pred    <- matched$pred
pheno   <- as.data.frame(matched$pheno_matched)
rm(matched); gc()
stopifnot(identical(pheno$Methylation_ID, colnames(obs)), identical(rownames(obs), rownames(pred)))

covariate_cols <- c("Age", "PC1", "PC2", "PC3", "PC4", "PC5", "CD8T", "CD4T", "NK", "Bcell", "Mono")
keep  <- complete.cases(pheno[, c("CT_harm", covariate_cols)])
pheno <- pheno[keep, ]
obs   <- obs[, keep, drop = FALSE]
pred  <- pred[, keep, drop = FALSE]
n     <- nrow(pheno)
exposure <- pheno$CT_harm
cat("Analytic N:", n, "of", length(keep), "\n")
print(table(CT_harm = exposure))

## SVs from the 20,000 most variable CpGs (M-values)
n_sv <- 5
top  <- order(-apply(obs, 1, var))[1:min(20000, nrow(obs))]
M_sv <- log2(obs[top, ] / (1 - obs[top, ]))
mod  <- model.matrix(~ CT_harm + ., data = pheno[, c("CT_harm", covariate_cols)])
mod0 <- model.matrix(~ ., data = pheno[, covariate_cols])
sv   <- sva(M_sv, mod, mod0, n.sv = n_sv)$sv
colnames(sv) <- paste0("SV", seq_len(n_sv))
covar <- data.frame(pheno[, covariate_cols], sv, row.names = pheno$Methylation_ID)
rm(M_sv); gc()

conc  <- fread(file.path(results_dir, paste0("obj1_concordance_", cohort, "_perCpG.csv")))[CpG %in% rownames(obs)]
tiers <- list(r0.5 = conc[pearson_r >= 0.5, CpG], r0.1 = conc[pearson_r >= 0.1, CpG], all = rownames(obs))
print(lengths(tiers))

saveRDS(list(ids = pheno$Methylation_ID, exposure = exposure, covar = covar,
             covariate_cols = covariate_cols, n_sv = n_sv, tiers = tiers),
        file.path(results_dir, paste0("obj2_", cohort, "_setup.rds")))
fwrite(data.table(cohort = cohort, n_samples = n, n_unexposed = sum(exposure == 0), n_exposed = sum(exposure == 1),
                  n_sv = n_sv, cpg_set = names(tiers), n_cpgs = lengths(tiers)),
       file.path(results_dir, paste0("obj2_", cohort, "_setup_summary.csv")))

df <- n - 2 - ncol(covar)
lambda <- function(p) median(qchisq(p, 1, lower.tail = FALSE), na.rm = TRUE) / qchisq(0.5, 1)

## writes one file per tier and returns the tier summaries
write_tiers <- function(res, model) {
  res[, `:=`(ci_lower = beta - qt(0.975, df) * se, ci_upper = beta + qt(0.975, df) * se)]
  rbindlist(lapply(names(tiers), function(tr) {
    d <- res[CpG %in% tiers[[tr]]]
    d[, fdr := p.adjust(p, "BH")]
    fwrite(d[order(p)], file.path(results_dir, paste0("obj2_", cohort, "_", model, "_", tr, ".csv")))
    data.table(cohort = cohort, model = model, cpg_set = tr, n_samples = n, n_sv = n_sv, n_cpgs = nrow(d),
               lambda = lambda(d$p), p_0.05 = sum(d$p < 0.05, na.rm = TRUE), fdr_0.05 = sum(d$fdr < 0.05, na.rm = TRUE),
               p_1e5 = sum(d$p < 1e-5, na.rm = TRUE), p_1.1e7 = sum(d$p < 1.1e-7, na.rm = TRUE),
               min_p = min(d$p, na.rm = TRUE), top_cpg = d$CpG[which.min(d$p)])
  }))
}

########################################################################################################
############# 2a) Residual model (primary) #############################################################
########################################################################################################
## Step 1: observed ~ predicted per CpG, no covariates. Step 2: residuals ~ CT_harm + covariates + SVs

pred_c <- pred - rowMeans(pred)
obs_c  <- obs  - rowMeans(obs)
resid  <- obs_c - (rowSums(pred_c * obs_c) / rowSums(pred_c^2)) * pred_c
rm(obs_c, pred_c); gc()

fit <- cpg.assoc(resid, exposure, covar, large.data = TRUE)
res <- data.table(CpG = as.character(fit$results$CPG.Labels), n = n, df = df,
                  beta = fit$coefficients$effect.size, se = fit$coefficients$std.error,
                  t = fit$results$T.statistic, p = fit$results$P.value)
summ_residual <- write_tiers(res, "residual")
print(summ_residual)
rm(resid, fit, res); gc()

########################################################################################################
############# 2b) Adjusted model (sensitivity) #########################################################
########################################################################################################
## observed ~ CT_harm + predicted + covariates + SVs, closed form per CpG (Frisch-Waugh-Lovell)

X  <- model.matrix(~ ., data = covar)
Mx <- diag(n) - X %*% solve(crossprod(X)) %*% t(X)
e  <- as.vector(Mx %*% exposure)
Y  <- Mx %*% t(obs)
P  <- Mx %*% t(pred)
See <- sum(e^2)
Sep <- colSums(e * P)
Spp <- colSums(P^2)
Sey <- colSums(e * Y)
Spy <- colSums(P * Y)
Syy <- colSums(Y^2)
rm(Y, P, Mx); gc()
det <- See * Spp - Sep^2
b_e <- (Spp * Sey - Sep * Spy) / det
b_p <- (See * Spy - Sep * Sey) / det
df_adj <- n - 2 - ncol(X)
se  <- sqrt((Syy - b_e * Sey - b_p * Spy) / df_adj * Spp / det)
## constant predicted methylation: not estimable, as in the other two models
const <- rowSums((pred - rowMeans(pred))^2) == 0
b_e[const] <- NA
se[const]  <- NA

res <- data.table(CpG = rownames(obs), n = n, df = df_adj, beta = b_e, se = se, t = b_e / se)
res[, p := 2 * pt(-abs(t), df_adj)]
summ_adjusted <- write_tiers(res, "adjusted")
print(summ_adjusted)
rm(res); gc()

########################################################################################################
############# 2c) Delta model (sensitivity) ############################################################
########################################################################################################
## z-scored observed minus z-scored predicted ~ CT_harm + covariates + SVs; effects in SD units

delta_z <- t(scale(t(obs))) - t(scale(t(pred)))
fit <- cpg.assoc(delta_z, exposure, covar, large.data = TRUE)
res <- data.table(CpG = as.character(fit$results$CPG.Labels), n = n, df = df,
                  beta = fit$coefficients$effect.size, se = fit$coefficients$std.error,
                  t = fit$results$T.statistic, p = fit$results$P.value)
summ_delta <- write_tiers(res, "delta")
print(summ_delta)
rm(delta_z, fit, res); gc()

########################################################################################################
############# Summary ##################################################################################
########################################################################################################

summary_dt <- rbind(summ_residual, summ_adjusted, summ_delta)
print(summary_dt)
fwrite(summary_dt, file.path(results_dir, paste0("obj2_", cohort, "_summary.csv")))
sessionInfo()
