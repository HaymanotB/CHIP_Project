## DCHS - Objective 2 DMR analysis (dmrff) for the three models (3a-3c); run after obj2_DCHS_EWAS.R
## Candidate regions: CpGs within 500 bp seeded by nominal p < 0.05 from the EWAS, combined using the CpG-CpG
## correlation of each model's residuals. Bonferroni (p.adjust) and BH over all tests dmrff counts, per tier.
## Also saves a dmrff.pre object per model and tier (summary-level) for obj2_META_DMR.R.
## Inputs: obj2_dchs_setup.rds and obj2_dchs_<model>_all.csv from obj2_DCHS_EWAS.R.
## Memory: ~8 GB. Runtime ~30 min.

rm(list = ls())
gc()

if (!requireNamespace("dmrff", quietly = TRUE)) remotes::install_github("perishky/dmrff")
invisible(lapply(c("dmrff", "data.table", "IlluminaHumanMethylationEPICanno.ilm10b4.hg19"), library, character.only = TRUE))

cohort      <- "dchs"
results_dir <- "/scratch/brhhay001/DCHS/results"

########################################################################################################
############# Inputs ###################################################################################
########################################################################################################

setup   <- readRDS(file.path(results_dir, paste0("obj2_", cohort, "_setup.rds")))
matched <- readRDS(file.path(results_dir, paste0("obj1_", cohort, "_matched_obs_pred.rds")))
obs  <- matched$obs[, setup$ids]
pred <- matched$pred[, setup$ids]
rm(matched); gc()
X <- model.matrix(~ exposure + ., data = data.frame(exposure = setup$exposure, setup$covar))
residualise <- function(m) m - (m %*% X) %*% solve(crossprod(X)) %*% t(X)

ann <- as.data.frame(getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19))

## dmrff per tier for one model; meth is that model's residual matrix (CpGs x samples)
run_dmr <- function(model, meth) {
  ewas <- fread(file.path(results_dir, paste0("obj2_", cohort, "_", model, "_all.csv")))
  ewas <- ewas[is.finite(beta) & is.finite(se) & CpG %in% rownames(ann)]
  ewas[, `:=`(chr = ann[CpG, "chr"], pos = ann[CpG, "pos"], gene = ann[CpG, "UCSC_RefGene_Name"])]
  setorder(ewas, chr, pos)

  rbindlist(lapply(names(setup$tiers), function(tr) {
    e <- ewas[CpG %in% setup$tiers[[tr]]]
    m <- meth[e$CpG, , drop = FALSE]
    dmrs <- dmrff(estimate = e$beta, se = e$se, p.value = e$p, methylation = m,
                  chr = e$chr, pos = e$pos, maxgap = 500, p.cutoff = 0.05, verbose = TRUE)
    pre <- dmrff.pre(estimate = e$beta, se = e$se, methylation = m, chr = e$chr, pos = e$pos, maxsize = 20, verbose = TRUE)
    saveRDS(pre, file.path(results_dir, paste0("obj2_", cohort, "_dmrff_", model, "_", tr, "_pre.rds")))

    dmrs <- if (is.null(dmrs)) data.table() else as.data.table(dmrs)[n > 1]
    if (nrow(dmrs)) {
      dmrs[, fdr := p.adjust(p.value, "BH", n = number.tests[1])]
      dmrs[, region.idx := .I]
      sites <- e[, .(chr, pos = as.numeric(pos), CpG, gene)][dmrs, on = .(chr, pos >= start, pos <= end),
                 .(region.idx = i.region.idx, CpG = x.CpG, gene = x.gene), nomatch = 0L]
      reg <- sites[, .(cpgs = paste(CpG, collapse = ";"),
                       genes = paste(setdiff(unique(unlist(strsplit(gene, ";"))), ""), collapse = ";")), by = region.idx]
      dmrs <- merge(dmrs, reg, by = "region.idx", all.x = TRUE)[order(p.value)]
    }
    fwrite(dmrs, file.path(results_dir, paste0("obj2_", cohort, "_dmrff_", model, "_", tr, ".csv")))
    data.table(cohort = cohort, model = model, cpg_set = tr, n_samples = ncol(m), n_cpgs = nrow(e),
               n_candidate_regions = nrow(dmrs), n_tests = if (nrow(dmrs)) dmrs$number.tests[1] else NA,
               bonferroni_0.05 = if (nrow(dmrs)) sum(dmrs$p.adjust < 0.05) else 0L,
               fdr_0.05 = if (nrow(dmrs)) sum(dmrs$fdr < 0.05) else 0L,
               min_p = if (nrow(dmrs)) dmrs$p.value[1] else NA,
               top_region = if (nrow(dmrs)) dmrs[1, paste0(chr, ":", start, "-", end)] else NA,
               top_region_genes = if (nrow(dmrs)) dmrs$genes[1] else NA)
  }))
}

########################################################################################################
############# 3a) Residual model ######################################################################
########################################################################################################

pred_c <- pred - rowMeans(pred)
obs_c  <- obs  - rowMeans(obs)
meth   <- residualise(obs_c - (rowSums(pred_c * obs_c) / rowSums(pred_c^2)) * pred_c)
rm(obs_c, pred_c); gc()
summ_residual <- run_dmr("residual", meth)
print(summ_residual)
rm(meth); gc()

########################################################################################################
############# 3b) Adjusted model ######################################################################
########################################################################################################
## residuals after CT_harm, covariates, SVs and the CpG's own predicted methylation

Mx <- diag(ncol(obs)) - X %*% solve(crossprod(X)) %*% t(X)
Y  <- Mx %*% t(obs)
P  <- Mx %*% t(pred)
rm(Mx); gc()
meth <- t(Y - sweep(P, 2, colSums(Y * P) / colSums(P^2), "*"))
rownames(meth) <- rownames(obs)
rm(Y, P); gc()
summ_adjusted <- run_dmr("adjusted", meth)
print(summ_adjusted)
rm(meth); gc()

########################################################################################################
############# 3c) Delta model #########################################################################
########################################################################################################

meth <- residualise(t(scale(t(obs))) - t(scale(t(pred))))
summ_delta <- run_dmr("delta", meth)
print(summ_delta)
rm(meth); gc()

########################################################################################################
############# Summary ##################################################################################
########################################################################################################

summary_dt <- rbind(summ_residual, summ_adjusted, summ_delta)
print(summary_dt)
fwrite(summary_dt, file.path(results_dir, paste0("obj2_", cohort, "_dmrff_summary.csv")))
sessionInfo()
