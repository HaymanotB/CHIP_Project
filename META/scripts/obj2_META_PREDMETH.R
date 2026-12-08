## META - genetically predicted methylation and CT_harm: GTP + DCHS fixed-effect meta-analysis
## Run after obj2_GTP_PREDMETH.R and obj2_DCHS_PREDMETH.R. Inverse-variance fixed effect, Cochran Q and I2, on CpGs
## well predicted in both cohorts (Objective 1 Pearson r >= 0.5 in each); FDR (BH).

rm(list = ls())
gc()

library(data.table)

base    <- "/scratch/brhhay001"
out_dir <- file.path(base, "META", "results")
lambda <- function(p) median(qchisq(p, 1, lower.tail = FALSE), na.rm = TRUE) / qchisq(0.5, 1)

read_cohort <- function(coh) {
  r  <- fread(file.path(base, coh, "results", paste0("obj2_", tolower(coh), "_predmeth_CT_harm_r0.5.csv")))
  c1 <- fread(file.path(base, coh, "results", paste0("obj1_concordance_", tolower(coh), "_perCpG.csv")))
  merge(r[is.finite(se), .(CpG, beta, se, p)], c1[, .(CpG, r = pearson_r)], by = "CpG")
}

m <- merge(read_cohort("GTP"), read_cohort("DCHS"), by = "CpG", suffixes = c("_gtp", "_dchs"))
m[, `:=`(w_gtp = 1 / se_gtp^2, w_dchs = 1 / se_dchs^2)]
m[, beta_meta := (w_gtp * beta_gtp + w_dchs * beta_dchs) / (w_gtp + w_dchs)]
m[, se_meta := 1 / sqrt(w_gtp + w_dchs)]
m[, p_meta := 2 * pnorm(-abs(beta_meta / se_meta))]
m[, Q := w_gtp * (beta_gtp - beta_meta)^2 + w_dchs * (beta_dchs - beta_meta)^2]
m[, `:=`(p_het = pchisq(Q, 1, lower.tail = FALSE), I2 = pmax(0, (Q - 1) / Q) * 100,
         same_direction = sign(beta_gtp) == sign(beta_dchs))]

d <- m[r_gtp >= 0.5 & r_dchs >= 0.5]
d[, fdr := p.adjust(p_meta, "BH")]
fwrite(d[order(p_meta)], file.path(out_dir, "obj2_meta_predmeth_r0.5.csv"))
summary_dt <- data.table(cpg_set = "r0.5", n_cpgs = nrow(d), lambda_meta = lambda(d$p_meta), lambda_gtp = lambda(d$p_gtp),
                         lambda_dchs = lambda(d$p_dchs), p_0.05 = sum(d$p_meta < 0.05), fdr_0.05 = sum(d$fdr < 0.05),
                         p_1e5 = sum(d$p_meta < 1e-5), min_p = min(d$p_meta), top_cpg = d$CpG[which.min(d$p_meta)],
                         pct_same_direction = 100 * mean(d$same_direction), cor_beta = cor(d$beta_gtp, d$beta_dchs))
print(summary_dt)
fwrite(summary_dt, file.path(out_dir, "obj2_meta_predmeth_summary.csv"))
sessionInfo()
