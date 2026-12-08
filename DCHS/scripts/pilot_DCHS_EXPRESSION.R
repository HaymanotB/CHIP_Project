## DCHS pilot - cis associations between top-ranked CT_harm CpGs and gene expression (maternal whole-blood RNA-seq
## at enrolment, same day as the methylation sample). No CpG reached FDR<0.05 in Objective 2, so the candidates are
## the 10 top-ranked DCHS CpGs (smallest p) in the well-predicted panel (r >= 0.5) of
## (1) the primary residual model, tested with observed methylation (percentage points), and
## (2) the delta model, tested with delta = z(observed) - z(predicted), z-scored per CpG as in Objective 2 (SD units).
## Linkage: Methylation_ID -> EDTA Barcode (EPIC sample sheet) -> pid_child (maternal_epigentic_IDs.xlsx)
## -> RNA Barcode (Barcodes sheet) -> gene_counts column "s<Barcode>".
## Expression: TMM-normalised log2 CPM (edgeR) of genes passing filterByExpr in all RNA-seq samples.
## cis: genes with a TSS within 250 kb of the CpG (hg19). Models: expression ~ observed methylation + Age + PC1-5 + cells;
## expression ~ delta + same covariates; expression ~ CT_harm + same covariates. FDR (BH) within each candidate set.
## Memory: ~8 GB. Runtime ~10 min (reading the xlsx is the slow step).

rm(list = ls())
gc()

bioc <- c("edgeR", "EnsDb.Hsapiens.v75", "IlluminaHumanMethylationEPICanno.ilm10b4.hg19")
missing <- bioc[!sapply(bioc, requireNamespace, quietly = TRUE)]
if (length(missing)) BiocManager::install(missing, update = FALSE)
invisible(lapply(c("data.table", "readxl", bioc), library, character.only = TRUE))

cohort      <- "dchs"
data_dir    <- "/scratch/brhhay001/DCHS/data"
results_dir <- "/scratch/brhhay001/DCHS/results"
window      <- 250000

########################################################################################################
############# 1) Setup: methylation, expression and candidate CpGs #####################################
########################################################################################################

setup   <- readRDS(file.path(results_dir, paste0("obj2_", cohort, "_setup.rds")))
matched <- readRDS(file.path(results_dir, paste0("obj1_", cohort, "_matched_obs_pred.rds")))
top10 <- function(model) fread(file.path(results_dir, paste0("obj2_", cohort, "_", model, "_r0.5.csv")))[order(p)][1:10, CpG]
sets  <- list(residual = top10("residual"), delta = top10("delta"))
print(sets)

obs   <- matched$obs[unique(unlist(sets)), setup$ids]
pred  <- matched$pred[sets$delta, setup$ids]
delta <- t(scale(t(obs[sets$delta, ]))) - t(scale(t(pred)))
rm(matched, pred); gc()

counts  <- as.data.frame(read_excel(file.path(data_dir, "gene_count_maternal_RNA_enrolment.xlsx"), sheet = "gene_counts"))
rownames(counts) <- counts[[1]]
counts  <- as.matrix(counts[, -1])
rna_ids <- as.data.table(read_excel(file.path(data_dir, "gene_count_maternal_RNA_enrolment.xlsx"), sheet = "Barcodes"))

dge <- DGEList(counts)
dge <- dge[filterByExpr(dge), , keep.lib.sizes = FALSE]
dge <- calcNormFactors(dge)
logcpm <- cpm(dge, log = TRUE, prior.count = 2)
rm(counts, dge); gc()

## link methylation samples to RNA samples through the participant ID
meth_ids <- as.data.table(read_excel(file.path(data_dir, "maternal_epigentic_IDs.xlsx")))[, .(pid_child, Barcode)]
sheet    <- fread(file.path(data_dir, "Drakenstein_mothers_EPIC_noDup_samplesheet_IDs.csv"))[, .(Barcode, Methylation_ID)]
link <- merge(data.table(Methylation_ID = setup$ids), sheet, by = "Methylation_ID", all.x = TRUE)
link <- merge(link, meth_ids, by = "Barcode", all.x = TRUE)
link <- merge(link, rna_ids[, .(pid_child, rna = paste0("s", Barcode))], by = "pid_child", all.x = TRUE)
linkage <- data.table(step = c("Objective 2 analytic sample", "with EPIC sample-sheet barcode", "with participant ID (pid_child)",
                               "with an RNA-seq sample", "RNA-seq sample in gene_counts after filtering"),
                      n = c(length(setup$ids), sum(!is.na(link$Barcode)), sum(!is.na(link$pid_child)),
                            sum(!is.na(link$rna)), sum(link$rna %in% colnames(logcpm))))
print(linkage)
fwrite(linkage, file.path(results_dir, "pilot_dchs_expression_linkage.csv"))
link <- link[rna %in% colnames(logcpm)]
link <- link[match(intersect(setup$ids, Methylation_ID), Methylation_ID)]

keep  <- match(link$Methylation_ID, setup$ids)
expr  <- logcpm[, link$rna]
meth  <- list(residual = obs[sets$residual, link$Methylation_ID] * 100, delta = delta[, link$Methylation_ID])
ct    <- setup$exposure[keep]
covar <- as.matrix(setup$covar[keep, c("Age", paste0("PC", 1:5), "CD8T", "CD4T", "NK", "Bcell", "Mono")])
print(table(CT_harm = ct))

ann   <- getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
genes <- genes(EnsDb.Hsapiens.v75)
tss   <- data.table(gene = names(genes), symbol = genes$gene_name, chr = paste0("chr", as.character(seqnames(genes))),
                    tss = ifelse(as.character(strand(genes)) == "+", start(genes), end(genes)))
tss   <- tss[gene %in% rownames(expr)]

########################################################################################################
############# 2) CpG - cis gene expression #############################################################
########################################################################################################

fit_one <- function(y, x) {
  s <- summary(lm(y ~ x + covar))$coefficients
  c(beta = s[2, 1], se = s[2, 2], p = s[2, 4])
}

pairs <- rbindlist(lapply(names(sets), function(s) rbindlist(lapply(sets[[s]], function(cg) {
  g <- tss[chr == ann[cg, "chr"] & abs(tss - ann[cg, "pos"]) <= window]
  if (!nrow(g)) return(NULL)
  res <- t(vapply(g$gene, function(gn) fit_one(expr[gn, ], meth[[s]][cg, ]), numeric(3)))
  data.table(set = s, CpG = cg, cpg_gene = ann[cg, "UCSC_RefGene_Name"], gene = g$gene, symbol = g$symbol,
             distance_kb = (g$tss - ann[cg, "pos"]) / 1000, res)
}))))
pairs[, set := factor(set, levels = names(sets))]
pairs[, fdr := p.adjust(p, "BH"), by = set]
setorder(pairs, set, p)
fwrite(pairs, file.path(results_dir, "pilot_dchs_expression_cpg_gene.csv"))
print(pairs[, .(n_pairs = .N, n_cpgs = uniqueN(CpG), p_0.05 = sum(p < 0.05), fdr_0.05 = sum(fdr < 0.05), min_p = min(p)), by = set])

########################################################################################################
############# 3) CT_harm - cis gene expression #########################################################
########################################################################################################

genes_tested <- unique(pairs[, .(set, gene, symbol)])
ct_expr <- cbind(genes_tested, t(vapply(genes_tested$gene, function(gn) fit_one(expr[gn, ], ct), numeric(3))))
ct_expr[, fdr := p.adjust(p, "BH"), by = set]
setorder(ct_expr, set, p)
fwrite(ct_expr, file.path(results_dir, "pilot_dchs_expression_ctharm.csv"))

summary_dt <- merge(
  pairs[, .(n_women = nrow(link), n_cpgs = uniqueN(CpG), n_pairs = .N, pairs_p0.05 = sum(p < 0.05),
            pairs_fdr0.05 = sum(fdr < 0.05), top_pair = paste(CpG[1], symbol[1]), top_p = p[1], top_fdr = fdr[1]), by = set],
  ct_expr[, .(n_genes = .N, ctharm_p0.05 = sum(p < 0.05), ctharm_fdr0.05 = sum(fdr < 0.05), ctharm_min_p = min(p)), by = set],
  by = "set")
print(summary_dt)
fwrite(summary_dt, file.path(results_dir, "pilot_dchs_expression_summary.csv"))
sessionInfo()
