## META - Objective 2 GTP + DCHS DMR meta-analysis (dmrff.meta) for the three models (6a-6c)
## Run after obj2_GTP_DMR.R and obj2_DCHS_DMR.R. Combines the per-cohort dmrff.pre objects tier by tier
## (CpGs present in both cohorts). Bonferroni (p.adjust) and BH over all tests dmrff counts.

rm(list = ls())
gc()

invisible(lapply(c("dmrff", "data.table", "IlluminaHumanMethylationEPICanno.ilm10b4.hg19"), library, character.only = TRUE))

base    <- "/scratch/brhhay001"
out_dir <- file.path(base, "META", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
thresholds <- c(r0.5 = 0.5, r0.1 = 0.1)

ann <- as.data.table(getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19))[, .(CpG = Name, chr, pos = as.numeric(pos), gene = UCSC_RefGene_Name)]

read_cohort <- function(coh, model) {
  r  <- fread(file.path(base, coh, "results", paste0("obj2_", tolower(coh), "_", model, "_all.csv")))
  c1 <- fread(file.path(base, coh, "results", paste0("obj1_concordance_", tolower(coh), "_perCpG.csv")))
  merge(r[is.finite(se), .(CpG)], c1[, .(CpG, r = pearson_r)], by = "CpG")
}

run_meta_dmr <- function(model) {
  m <- merge(read_cohort("GTP", model), read_cohort("DCHS", model), by = "CpG", suffixes = c("_gtp", "_dchs"))
  tier_cpgs <- c(lapply(thresholds, function(t) m[r_gtp >= t & r_dchs >= t, CpG]), list(all = m$CpG))

  rbindlist(lapply(names(tier_cpgs), function(tr) {
    pre <- lapply(c(gtp = "GTP", dchs = "DCHS"), function(coh)
      readRDS(file.path(base, coh, "results", paste0("obj2_", tolower(coh), "_dmrff_", model, "_", tr, "_pre.rds"))))
    meta <- dmrff.meta(pre, maxgap = 500, p.cutoff = 0.05, verbose = TRUE)
    dmrs <- if (is.null(meta$dmrs)) data.table() else as.data.table(meta$dmrs)[n > 1]
    if (nrow(dmrs)) {
      dmrs[, fdr := p.adjust(p.value, "BH", n = number.tests[1])]
      dmrs[, region.idx := .I]
      sites <- ann[CpG %in% tier_cpgs[[tr]]][dmrs, on = .(chr, pos >= start, pos <= end),
                   .(region.idx = i.region.idx, CpG = x.CpG, gene = x.gene), nomatch = 0L]
      reg <- sites[, .(cpgs = paste(CpG, collapse = ";"),
                       genes = paste(setdiff(unique(unlist(strsplit(gene, ";"))), ""), collapse = ";")), by = region.idx]
      dmrs <- merge(dmrs, reg, by = "region.idx", all.x = TRUE)[order(p.value)]
    }
    fwrite(dmrs, file.path(out_dir, paste0("obj2_meta_dmrff_", model, "_", tr, ".csv")))
    data.table(model = model, cpg_set = tr, n_cpgs_meta = nrow(meta$ewas), n_candidate_regions = nrow(dmrs),
               n_tests = if (nrow(dmrs)) dmrs$number.tests[1] else NA,
               bonferroni_0.05 = if (nrow(dmrs)) sum(dmrs$p.adjust < 0.05) else 0L,
               fdr_0.05 = if (nrow(dmrs)) sum(dmrs$fdr < 0.05) else 0L,
               min_p = if (nrow(dmrs)) dmrs$p.value[1] else NA,
               top_region = if (nrow(dmrs)) dmrs[1, paste0(chr, ":", start, "-", end)] else NA,
               top_region_genes = if (nrow(dmrs)) dmrs$genes[1] else NA)
  }))
}

########################################################################################################
############# 6a) Residual model (primary) #############################################################
########################################################################################################

summ_residual <- run_meta_dmr("residual")
print(summ_residual)

########################################################################################################
############# 6b) Adjusted model #######################################################################
########################################################################################################

summ_adjusted <- run_meta_dmr("adjusted")
print(summ_adjusted)

########################################################################################################
############# 6c) Delta model ##########################################################################
########################################################################################################

summ_delta <- run_meta_dmr("delta")
print(summ_delta)

########################################################################################################
############# Summary ##################################################################################
########################################################################################################

summary_dt <- rbind(summ_residual, summ_adjusted, summ_delta)
print(summary_dt)
fwrite(summary_dt, file.path(out_dir, "obj2_meta_dmrff_summary.csv"))
sessionInfo()
