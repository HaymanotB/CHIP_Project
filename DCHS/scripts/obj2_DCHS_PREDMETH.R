## DCHS - genetically predicted methylation and childhood adversity (gene-environment correlation, cf. Dalvie et al. 2020,
## Transl Psychiatry 10:38), in the well-predicted CpGs (Objective 1 Pearson r >= 0.5).
## Per CpG: predicted methylation ~ CT_harm + Age + PC1-5; FDR (BH). Also tests the Objective 2 primary-model assumption
## that the predicted component is independent of CT_harm.
## Memory: ~4 GB. Runtime ~5 min.

rm(list = ls())
gc()

library(data.table)

cohort      <- "dchs"
results_dir <- "/scratch/brhhay001/DCHS/results"

########################################################################################################
############# 1) Setup ##################################################################################
########################################################################################################

matched <- readRDS(file.path(results_dir, paste0("obj1_", cohort, "_matched_obs_pred.rds")))
setup   <- readRDS(file.path(results_dir, paste0("obj2_", cohort, "_setup.rds")))
pheno   <- as.data.frame(matched$pheno_matched)
pheno   <- pheno[match(setup$ids, pheno$Methylation_ID), ]
pred    <- matched$pred[setup$tiers$r0.5, setup$ids]
rm(matched); gc()
pred <- pred[apply(pred, 1, var) > 0, ]

covar <- as.matrix(pheno[, c("Age", paste0("PC", 1:5))])
cat("N:", ncol(pred), " CpGs (r >= 0.5):", nrow(pred), "\n")

lambda <- function(p) median(qchisq(p, 1, lower.tail = FALSE), na.rm = TRUE) / qchisq(0.5, 1)

## per-CpG OLS of predicted methylation on the exposure and covariates, all CpGs at once
assoc <- function(exposure, label) {
  X <- cbind(1, exposure, covar)
  XtXi <- solve(crossprod(X))
  B <- pred %*% (X %*% XtXi)
  df <- ncol(pred) - ncol(X)
  s2 <- rowSums((pred - tcrossprod(B, X))^2) / df
  res <- data.table(CpG = rownames(pred), n = ncol(pred), df = df, beta = B[, 2], se = sqrt(s2 * XtXi[2, 2]))
  res[, `:=`(t = beta / se, p = 2 * pt(-abs(beta / se), df))]
  res[, fdr := p.adjust(p, "BH")]
  fwrite(res[order(p)], file.path(results_dir, paste0("obj2_", cohort, "_predmeth_", label, "_r0.5.csv")))
  data.table(cohort = cohort, exposure = label, cpg_set = "r0.5", n_samples = ncol(pred), n_cpgs = nrow(res),
             lambda = lambda(res$p), p_0.05 = sum(res$p < 0.05), fdr_0.05 = sum(res$fdr < 0.05),
             p_1e5 = sum(res$p < 1e-5), min_p = min(res$p), top_cpg = res$CpG[which.min(res$p)])
}

########################################################################################################
############# 2) CT_harm ################################################################################
########################################################################################################

summ <- assoc(setup$exposure, "CT_harm")
print(summ)

fwrite(summ, file.path(results_dir, paste0("obj2_", cohort, "_predmeth_summary.csv")))
sessionInfo()
