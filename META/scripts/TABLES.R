## META - Part B Tables 1-5 and Part C Tables S1-S14, built from the saved results of the cohort and META scripts.
## Run after all obj1-obj4 scripts, pilot_DCHS_EXPRESSION.R and combat_check_GTP.R. One CSV per table is written to
## META/results/tables. Memory: ~4 GB. Runtime ~2 min.

rm(list = ls())
gc()

invisible(lapply(c("data.table", "IlluminaHumanMethylationEPICanno.ilm10b4.hg19"), library, character.only = TRUE))

base    <- "/scratch/brhhay001"
out_dir <- file.path(base, "META", "results", "tables")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

res <- function(cohort, file) fread(file.path(base, cohort, "results", file))
save_table <- function(dt, name) fwrite(dt, file.path(out_dir, paste0(name, ".csv")), bom = TRUE)

fp  <- function(p) ifelse(is.na(p), NA_character_,
                   ifelse(p < 0.001, formatC(p, format = "e", digits = 1),
                          ifelse(p < 0.01, formatC(p, format = "f", digits = 3), trimws(formatC(signif(p, 2), format = "fg", digits = 2, flag = "#")))))
fe  <- function(p) formatC(p, format = "e", digits = 2)
fx  <- function(x, d) formatC(x, format = "f", digits = d)
fn  <- function(x) formatC(x, format = "d", big.mark = ",")
ci  <- function(lo, hi, d) paste0(fx(lo, d), ", ", fx(hi, d))

tiers  <- c(r0.5 = "r >= 0.5", r0.1 = "r >= 0.1", all = "All")
models <- c(residual = "Primary (residual)", adjusted = "Sensitivity 1 (adjusted)", delta = "Sensitivity 2 (delta)")
analyses <- c("GTP", "DCHS", "Meta")
keys <- function(dt) dt[, `:=`(m_ = match(model, names(models)), t_ = match(cpg_set, names(tiers)))][]

ann <- as.data.table(getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19))[, .(CpG = Name, gene = UCSC_RefGene_Name)]
ann[, gene := vapply(strsplit(gene, ";"), function(g) if (length(g)) paste(unique(g), collapse = ";") else "-", "")]


## Table 1 and Table S4: association summaries by cohort, model and tier
cohort_sum <- rbind(res("GTP", "obj2_gtp_summary.csv"), res("DCHS", "obj2_dchs_summary.csv"))
meta_sum   <- res("META", "obj2_meta_summary.csv")

t1 <- rbind(cohort_sum[model == "residual", .(Analysis = toupper(cohort), cpg_set, model, n_cpgs, lambda, `p_0.05`, `fdr_0.05`, p_1e5, min_p)],
            meta_sum[model == "residual", .(Analysis = "Meta-analysis", cpg_set, model, n_cpgs, lambda = lambda_meta, `p_0.05`, `fdr_0.05`, p_1e5, min_p)])
keys(t1)[, a_ := match(Analysis, c("GTP", "DCHS", "Meta-analysis"))]
setorder(t1, a_, t_)
save_table(t1[, .(Analysis, Tier = tiers[cpg_set], `CpGs tested` = fn(n_cpgs), lambda = fx(lambda, 2), `p<0.05` = fn(`p_0.05`),
                  `FDR<0.05` = `fdr_0.05`, `p<1e-5` = p_1e5, `Smallest p` = fp(min_p))], "Table_1")

ts4 <- cohort_sum[, .(Cohort = toupper(cohort), cpg_set, model, n_cpgs, lambda, `p_0.05`, `fdr_0.05`, p_1e5)]
keys(ts4)[, c_ := match(Cohort, c("DCHS", "GTP"))]
setorder(ts4, c_, t_, m_)
save_table(ts4[, .(Cohort, Tier = tiers[cpg_set], Model = models[model], `CpGs tested` = fn(n_cpgs), lambda = fx(lambda, 2),
                   `p<0.05` = fn(`p_0.05`), `FDR<0.05` = `fdr_0.05`, `p<1e-5` = p_1e5)], "Table_S4")


## Table 2: ten top-ranked CpGs per cohort in the r >= 0.5 panel (primary model)
top10 <- function(cohort) {
  coh <- tolower(cohort)
  r   <- res(cohort, paste0("obj1_concordance_", coh, "_perCpG.csv"))[, .(CpG, pearson_r)]
  merge(res(cohort, paste0("obj2_", coh, "_residual_r0.5.csv"))[order(p)][1:10], r, by = "CpG")[order(p)][, Cohort := cohort]
}
t2 <- rbind(top10("DCHS"), top10("GTP"))
save_table(t2[, .(Cohort, CpG, r = fx(pearson_r, 3), Beta = fx(beta, 4), SE = fx(se, 4), `95% CI` = ci(ci_lower, ci_upper, 4),
                  p = fe(p), FDR = fp(fdr))], "Table_2")


## Table S3: CpGs reaching p < 1e-5 under any model (all-CpG tier)
s3 <- function(cohort) {
  coh <- tolower(cohort)
  m   <- lapply(names(models), function(md) res(cohort, paste0("obj2_", coh, "_", md, "_all.csv"))[, .(CpG, beta, se, p)])
  names(m) <- names(models)
  hits <- unique(unlist(lapply(m, function(d) d[p < 1e-5, CpG])))
  r    <- res(cohort, paste0("obj1_concordance_", coh, "_perCpG.csv"))[CpG %in% hits, .(CpG, pearson_r)]
  out  <- m$residual[CpG %in% hits]
  out  <- merge(out, m$adjusted[CpG %in% hits, .(CpG, p_adjusted = p)], by = "CpG")
  out  <- merge(out, m$delta[CpG %in% hits, .(CpG, p_delta = p)], by = "CpG")
  merge(out, r, by = "CpG")[order(p)][, Cohort := cohort]
}
ts3 <- rbind(s3("DCHS"), s3("GTP"))
save_table(ts3[, .(Cohort, CpG, r = fx(pearson_r, 3), `Beta (primary)` = fx(beta, 4), SE = fx(se, 4),
                   `p, primary` = fe(p), `p, adjusted` = fe(p_adjusted), `p, delta` = fe(p_delta))], "Table_S3")


## Table 3, Table S10 and Table S11: gene set testing
path_sum <- rbind(res("GTP", "obj3_gtp_pathway_summary.csv"), res("DCHS", "obj3_dchs_pathway_summary.csv"),
                  res("META", "obj3_meta_pathway_summary.csv"))
path_sum[, Analysis := c(gtp = "GTP", dchs = "DCHS", meta = "Meta")[cohort]]
path_sum[, run := paste0(method, ", ", input)]
runs <- c("missMethyl, top 1,000 CpGs", "missMethyl, top 5,000 CpGs", "methylglm, all CpGs")
t3 <- path_sum[, {
  b <- .SD[which.min(min_p)]
  cell <- function(cl) .SD[collection == cl, paste0(fn(n_sets), " (", `fdr_0.05`, ")")]
  .(GO = cell("GO"), KEGG = cell("KEGG"), Reactome = cell("Reactome"),
    `Set with smallest p` = paste0(b$top_name, " (", b$collection, ")"), p = fp(b$min_p), FDR = fp(b$top_fdr))
}, by = .(Analysis, run)]
t3 <- t3[order(match(Analysis, analyses), match(run, runs))]
setnames(t3, "run", "Method, input")
save_table(t3, "Table_3")

path_res <- rbind(res("GTP", "obj3_gtp_pathway_results.csv.gz")[, Analysis := "GTP"],
                  res("DCHS", "obj3_dchs_pathway_results.csv.gz")[, Analysis := "DCHS"],
                  res("META", "obj3_meta_pathway_results.csv.gz")[, Analysis := "Meta"])
ts10 <- path_res[method == "missMethyl" & input == "top 1,000 CpGs"][order(p), head(.SD, 10), by = Analysis]
ts10 <- ts10[order(match(Analysis, analyses))]
save_table(ts10[, .(Analysis, Collection = collection, ID, `Gene set` = name, N, DE, p = fp(p), FDR = fp(fdr))], "Table_S10")

glm <- path_res[method == "methylglm"]
ts11 <- glm[fdr < 0.05][order(match(Analysis, analyses), p)]
ts11[, other := mapply(function(a, id) {
  o <- glm[ID == id & Analysis != a & Analysis != "Meta"]
  paste(o[order(match(Analysis, analyses)), paste(Analysis, fp(p))], collapse = "; ")
}, Analysis, ID)]
save_table(ts11[, .(Analysis, Collection = collection, ID, `Gene set` = name, N, p = fp(p), FDR = fp(fdr), `p, other cohort(s)` = other)],
           "Table_S11")


## Table 4: mediation through the ten top-ranked DCHS CpGs
t4 <- res("DCHS", "obj4_dchs_mediation_top10_bmi.csv")[order(acme_p)]
save_table(t4[, .(CpG, a = fx(alpha, 2), `p (a)` = fp(alpha_p), b = fx(beta, 2), `p (b)` = fp(beta_p),
                  `ACME (95% CI)` = paste0(fx(acme, 2), " (", ci(acme_lower, acme_upper, 2), ")"),
                  `p (FDR)` = paste0(fp(acme_p), " (", fp(acme_fdr), ")"))], "Table_4")


## Table 5 and Table S12: previously reported CpGs
cand <- res("DCHS", "obj4_dchs_literature_candidates.csv")
lit  <- rbind(res("DCHS", "obj4_dchs_mediation_adversity_bmi.csv")[, set := "adversity"],
              res("DCHS", "obj4_dchs_mediation_bmi_bmi.csv")[, set := "bmi"],
              res("DCHS", "obj4_dchs_mediation_mediator_bmi.csv")[, set := "mediator"])
path_label <- c(adversity = "Childhood adversity to CpG", bmi = "CpG to BMI", mediator = "Indirect effect")
set_label  <- c(adversity = "Adversity", bmi = "BMI", mediator = "Mediator")

rep_row <- function(d, label, reported, judged) {
  signed <- d[!is.na(concordant)]
  top    <- d[which.min(path_p)]
  same   <- if (nrow(signed)) paste0(sum(signed$concordant), "/", nrow(signed), " (",
                                     fp(binom.test(sum(signed$concordant), nrow(signed))$p.value), ")") else "Not applicable"
  data.table(`Set (source)` = label, `CpGs reported / tested` = paste0(reported, " / ", nrow(d)), `Path judged` = judged,
             `p<0.05` = sum(d$path_p < 0.05), `FDR<0.05` = sum(d$path_fdr < 0.05),
             `Smallest p (CpG)` = paste0(fp(top$path_p), " (", top$CpG, ")"), `Same direction (sign test p)` = same)
}
t5 <- rbindlist(c(
  lapply(c("adversity", "bmi"), function(s) rep_row(lit[set == s], paste0(set_label[s], " (", lit[set == s, source[1]], ")"),
                                                     cand[set == s, .N], path_label[s])),
  list(rep_row(lit[set == "mediator"], "Mediator, all", cand[set == "mediator", .N], path_label["mediator"])),
  lapply(c("Opsasnick 2024", "Chu 2018", "Houtepen 2016"), function(src)
    rep_row(lit[set == "mediator" & source == src], paste0("   ", src), cand[set == "mediator" & source == src, .N], path_label["mediator"]))
))
save_table(t5, "Table_5")

ts12 <- merge(lit, ann, by = "CpG", all.x = TRUE)
ts12[, `:=`(s_ = match(set, names(set_label)), src_ = match(source, c("Lussier 2023", "Demerath 2015", "Opsasnick 2024", "Chu 2018", "Houtepen 2016")))]
setorder(ts12, s_, src_, path_p)
ts12[, first := seq_len(.N) == 1, by = source]
save_table(ts12[, .(`Set (source)` = ifelse(first, paste0(set_label[set], " (", source, ")"), ""), CpG, Gene = fifelse(is.na(gene), "-", gene),
                    `Source effect` = ifelse(is.na(source_effect), "-", as.character(source_effect)),
                    `a (p)` = paste0(fx(alpha, 2), " (", fp(alpha_p), ")"), `b (p)` = paste0(fx(beta, 2), " (", fp(beta_p), ")"),
                    `ACME (95% CI)` = paste0(fx(acme, 2), " (", ci(acme_lower, acme_upper, 2), ")"),
                    `p, judged path (FDR)` = paste0(fp(path_p), " (", fp(path_fdr), ")"),
                    `Same sign` = ifelse(is.na(concordant), "-", ifelse(concordant, "Yes", "No")))], "Table_S12")


## Table S1, Table S2 and Table S5: sample characteristics
labels <- c(maternal_age_enr = "Maternal age at enrolment, years", maternal_height_anc = "Maternal height, cm",
            maternal_weight_anc = "Maternal weight, kg", Age = "Age, years", CD8T = "CD8T", CD4T = "CD4T", NK = "NK cells",
            Bcell = "B cells", Mono = "Monocytes", Neu = "Neutrophils", europe = "European ancestry proportion",
            oceania = "Oceanian ancestry proportion", africa = "African ancestry proportion",
            americas = "American ancestry proportion", cs_asia = "Central/South Asian ancestry proportion",
            e_asia = "East Asian ancestry proportion", PC1 = "Genetic PC1", PC2 = "Genetic PC2", PC3 = "Genetic PC3",
            PC4 = "Genetic PC4", PC5 = "Genetic PC5")
med_iqr <- function(s, d) mapply(function(v, d) {
  v <- as.numeric(v)
  paste0(fx(v[1], d), " (", fx(v[2], d), " to ", fx(v[3], d), ")")
}, strsplit(s, ", "), d)
descriptives <- function(cohort) {
  d <- res(cohort, paste0("obj1_", tolower(cohort), "_descriptives.csv"))
  dg <- ifelse(d$variable %in% c("europe", "oceania", "africa", "americas", "cs_asia", "e_asia", paste0("PC", 1:5)), 3, 2)
  d[, .(Characteristic = paste0(labels[variable], ", median (IQR)"), Overall = med_iqr(overall, dg),
        Unexposed = med_iqr(unexposed, dg), Exposed = med_iqr(exposed, dg), `P-value` = round(p, 3))]
}
save_table(descriptives("DCHS"), "Table_S1")
save_table(descriptives("GTP"), "Table_S2")

ptsd_labels <- c(trauma_ptsd_broad = "Trauma/PTSD (broad classification)", trauma_ptsd_strict = "Trauma/PTSD (strict classification)",
                 MINI_trauma_exposure_ANC = "MINI trauma exposure (antenatal)", MINI_PTSD_ANC = "MINI PTSD (antenatal)")
save_table(res("DCHS", "obj1_dchs_ptsd_measures.csv")[, .(Measure = ptsd_labels[measure], N = n, `N missing` = n_missing,
                                                          `Value counts (non-missing)` = values)], "Table_S5")


## Table S6: PTSD adjustment in DCHS
spec_labels <- c(base = "Base", ptsd_broad = "+ PTSD (broad)", ptsd_strict = "+ PTSD (strict)")
ts6 <- merge(res("DCHS", "obj2_dchs_ptsd_summary.csv"), res("DCHS", "obj2_dchs_ptsd_beta_comparison.csv"),
             by = c("model", "spec", "cpg_set"), all.x = TRUE)
keys(ts6)[, sp_ := match(spec, names(spec_labels))]
setorder(ts6, m_, sp_, t_)
save_table(ts6[, .(Model = models[model], Specification = spec_labels[spec], Tier = tiers[cpg_set], lambda = fx(lambda, 2),
                   `p<0.05` = fn(`p_0.05`), `FDR<0.05` = `fdr_0.05`, `p<1e-5` = p_1e5,
                   `r with base estimates` = ifelse(is.na(cor_beta_vs_base), "Reference", fx(cor_beta_vs_base, 5)),
                   `Median change (%)` = ifelse(is.na(median_abs_pct_change_beta), "Reference", fx(median_abs_pct_change_beta, 1)))],
           "Table_S6")


## Table S7: meta-analysis under all three models
ts7 <- setorder(keys(copy(meta_sum)), m_, t_)
save_table(ts7[, .(Model = models[model], Tier = tiers[cpg_set], CpGs = fn(n_cpgs), lambda = fx(lambda_meta, 2),
                   `p<0.05` = fn(`p_0.05`), `FDR<0.05` = `fdr_0.05`, `p<1e-5` = p_1e5,
                   `Smallest p (CpG)` = paste0(fp(min_p), " (", top_cpg, ")"), `Same direction (%)` = fx(pct_same_direction, 1),
                   `Cohort r` = fx(cor_beta, 2))], "Table_S7")


## Table S8: differentially methylated regions
dmr <- rbind(res("GTP", "obj2_gtp_dmrff_summary.csv")[, Analysis := "GTP"],
             res("DCHS", "obj2_dchs_dmrff_summary.csv")[, Analysis := "DCHS"],
             res("META", "obj2_meta_dmrff_summary.csv")[, Analysis := "Meta"], fill = TRUE)
keys(dmr)[, a_ := match(Analysis, analyses)]
setorder(dmr, m_, a_, t_)
save_table(dmr[, .(Model = models[model], Analysis, Tier = tiers[cpg_set], `Candidate regions` = n_candidate_regions,
                   `Bonferroni<0.05` = `bonferroni_0.05`, `FDR<0.05` = `fdr_0.05`, `Smallest p` = fp(min_p),
                   `Top region (genes)` = paste0(top_region, " (", ifelse(is.na(top_region_genes) | top_region_genes == "", "no gene",
                                                                         gsub(";", ", ", top_region_genes)), ")"))], "Table_S8")


## Table S9: power
power_file <- function(folder, md) {
  d <- res(folder, paste0("obj2_", tolower(folder), "_power_", md, "_summary.csv"))
  setnames(d, grep("^pct_cpgs_80pow", names(d)), c("small", "medium", "large"))
  lab <- if (folder == "META") "Meta" else folder
  d[, .(model, analysis = lab, cpg_set, n_tests, median_mdd, mdd_p10, mdd_p90, small, medium, large)]
}
pw <- rbindlist(lapply(names(models), function(md) rbindlist(lapply(c("GTP", "DCHS", "META"), power_file, md = md))))
keys(pw)[, a_ := match(analysis, analyses)]
setorder(pw, m_, a_, t_)
save_table(pw[, .(Model = models[model], Analysis = analysis, Tier = tiers[cpg_set], `CpGs tested` = fn(n_tests),
                  `Minimum detectable difference, median (10th to 90th percentile)` = paste0(fx(median_mdd, 2), " (", fx(mdd_p10, 2), " to ", fx(mdd_p90, 2), ")"),
                  `Small (1 point; 0.2 SD)` = fx(small, 1), `Medium (2 points; 0.5 SD)` = fx(medium, 1),
                  `Large (5 points; 0.8 SD)` = fx(large, 1))], "Table_S9")


## Table S13: methylation and gene expression in DCHS
ex <- res("DCHS", "pilot_dchs_expression_summary.csv")
ct <- res("DCHS", "pilot_dchs_expression_ctharm.csv")
col <- function(s) {
  e <- ex[set == s]
  g <- ct[set == s][which.min(p)]
  c(e$n_women, e$n_cpgs, e$n_pairs, e$pairs_p0.05, e$pairs_fdr0.05,
    paste0(sub(" ", " and ", e$top_pair), ", ", fp(e$top_p), " (", fp(e$top_fdr), ")"),
    e$n_genes, e$ctharm_p0.05, paste0(g$symbol, ", ", fp(g$p), " (", fp(g$fdr), ")"))
}
save_table(data.table(Measure = c("Women", "CpGs with a cis gene", "CpG-gene pairs", "Pairs with p<0.05", "Pairs with FDR<0.05",
                                  "Strongest pair, p (FDR)", "Genes tested for childhood adversity",
                                  "Genes with childhood adversity p<0.05", "Smallest childhood adversity p, gene (FDR)"),
                      `Primary model, top 10` = col("residual"), `Delta model, top 10` = col("delta")), "Table_S13")


## Table S14: GTP genomic inflation by batch-correction approach
cc <- res("GTP", "combat_check_GTP.csv")
options_lab <- c(A_combat_protect_CT = "ComBat, childhood adversity protected", B_combat_no_protect = "ComBat, nothing protected",
                 D_no_combat_chip_pos = "Chip and position as covariates", F_no_combat_no_batch = "No batch correction")
cov_lab <- c(none = "None", age_PC1_5_cells = "Age, PC1-5, cells", age_PC1_5_cells_methPC1_5 = "Age, PC1-5, cells + mPC1-5")
ts14 <- cc[option %in% names(options_lab) & covariates %in% names(cov_lab)]
ts14 <- ts14[order(match(option, names(options_lab)), match(covariates, names(cov_lab)))]
save_table(ts14[, .(`Batch correction` = options_lab[option], Covariates = cov_lab[covariates], lambda = fx(lambda, 2),
                    `lambda, permuted labels` = fx(perm_lambda_mean, 2), `Median t` = fx(median_t, 2),
                    `% CpGs t>0` = fx(100 * frac_pos, 1), `FDR<0.05` = fdr_hits)], "Table_S14")

sessionInfo()
