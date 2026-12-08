## META - Objective 3: gene set enrichment (GO, KEGG, Reactome) of the primary-model meta-analysis across all shared CpGs
## Run after obj2_META_EWAS.R. Following Maksimovic, Oshlack and Phipson 2021 (Genome Biol 22:173): missMethyl gometh
## (GO) and gsameth (KEGG, Reactome) on the top 1,000 ranked CpGs with all tested CpGs as background (primary), the
## top 5,000 as sensitivity, and methylGSA methylglm on all CpG p-values (gene sets of 5-5,000 genes) as a rank-based
## sensitivity analysis. KEGG gene sets are downloaded from the KEGG REST service, so this needs internet access.
## Memory: ~16 GB. Runtime ~30 min.

rm(list = ls())
gc()

bioc <- c("missMethyl", "methylGSA", "limma", "org.Hs.eg.db", "GO.db", "reactome.db", "IlluminaHumanMethylationEPICanno.ilm10b4.hg19")
missing <- bioc[!sapply(bioc, requireNamespace, quietly = TRUE)]
if (length(missing)) BiocManager::install(missing, update = FALSE)
invisible(lapply(c("data.table", bioc), library, character.only = TRUE))

cohort      <- "meta"
results_dir <- "/scratch/brhhay001/META/results"

########################################################################################################
############# 1) Setup: EWAS ranking, annotation and gene sets #########################################
########################################################################################################

ewas   <- fread(file.path(results_dir, "obj2_meta_residual_all.csv"))[is.finite(p_meta), .(CpG, t = z_meta, p = p_meta)]
ranked <- ewas[order(p, -abs(t))]$CpG
cat(length(ranked), "CpGs tested\n")

ann <- getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)

go_sets  <- lapply(AnnotationDbi::as.list(org.Hs.egGO2ALLEGS), unique)
go_names <- AnnotationDbi::Term(names(go_sets))

kegg_links <- getGeneKEGGLinks(species.KEGG = "hsa")
kegg_sets  <- split(kegg_links$GeneID, sub("^path:", "", kegg_links$PathwayID))
kegg_desc  <- getKEGGPathwayNames(species.KEGG = "hsa", remove.qualifier = TRUE)
kegg_names <- setNames(kegg_desc$Description, sub("^path:", "", kegg_desc$PathwayID))

reactome_sets  <- AnnotationDbi::as.list(reactomePATHID2EXTID)
reactome_sets  <- lapply(reactome_sets[grepl("^R-HSA-", names(reactome_sets))], unique)
reactome_names <- sapply(AnnotationDbi::as.list(reactomePATHID2NAME)[names(reactome_sets)], `[`, 1)
reactome_names <- sub("^Homo sapiens: ", "", reactome_names)

## keep Entrez IDs known to org.Hs.eg.db; methylglm maps them to gene symbols and stops on a set with none
valid_ids  <- AnnotationDbi::keys(org.Hs.eg.db, keytype = "ENTREZID")
clean_sets <- function(sets) Filter(length, lapply(sets, intersect, valid_ids))
go_sets       <- clean_sets(go_sets)
kegg_sets     <- clean_sets(kegg_sets)
reactome_sets <- clean_sets(reactome_sets)

saveRDS(list(GO = go_sets, KEGG = kegg_sets, Reactome = reactome_sets, date = Sys.Date()),
        file.path(results_dir, paste0("obj3_", cohort, "_gene_sets.rds")))
set_names <- list(GO = go_names, KEGG = kegg_names, Reactome = reactome_names)

run_missmethyl <- function(n_top) {
  sig <- head(ranked, n_top)
  go <- gometh(sig, ranked, collection = "GO", array.type = "EPIC", anno = ann)
  out <- list(data.table(collection = paste0("GO:", go$ONTOLOGY), ID = rownames(go), name = go$TERM,
                         N = go$N, DE = go$DE, p = go$P.DE, fdr = go$FDR))
  for (coll in c("KEGG", "Reactome")) {
    gs <- gsameth(sig, ranked, collection = if (coll == "KEGG") kegg_sets else reactome_sets, array.type = "EPIC", anno = ann)
    out[[coll]] <- data.table(collection = coll, ID = rownames(gs), name = set_names[[coll]][rownames(gs)],
                              N = gs$N, DE = gs$DE, p = gs$P.DE, fdr = gs$FDR)
  }
  rbindlist(out)[, `:=`(method = "missMethyl", input = paste0("top ", format(n_top, big.mark = ","), " CpGs"))]
}

########################################################################################################
############# 2) Primary: missMethyl, top 1,000 CpGs ###################################################
########################################################################################################

res_top1000 <- run_missmethyl(1000)
print(head(res_top1000[order(p)], 10))

########################################################################################################
############# 3) Sensitivity: missMethyl, top 5,000 CpGs ###############################################
########################################################################################################

res_top5000 <- run_missmethyl(5000)
print(head(res_top5000[order(p)], 10))

########################################################################################################
############# 4) Sensitivity: methylGSA methylglm, all CpGs ############################################
########################################################################################################

pv <- setNames(ewas$p, ewas$CpG)
res_glm <- rbindlist(lapply(c("GO", "KEGG", "Reactome"), function(coll) {
  sets <- switch(coll, GO = go_sets, KEGG = kegg_sets, Reactome = reactome_sets)
  r <- methylglm(cpg.pval = pv, array.type = "EPIC", GS.list = sets, GS.idtype = "ENTREZID", minsize = 5, maxsize = 5000)
  data.table(collection = coll, ID = r$ID, name = set_names[[coll]][r$ID], N = r$Size, DE = NA_real_, p = r$pvalue, fdr = r$padj)
}))[, `:=`(method = "methylglm", input = "all CpGs")]
print(head(res_glm[order(p)], 10))

########################################################################################################
############# Summary ##################################################################################
########################################################################################################

res <- rbind(res_top1000, res_top5000, res_glm)
setorder(res, method, input, collection, p)
fwrite(res, file.path(results_dir, paste0("obj3_", cohort, "_pathway_results.csv.gz")))

summary_dt <- res[, .(n_sets = .N, fdr_0.05 = sum(fdr < 0.05, na.rm = TRUE), min_p = min(p, na.rm = TRUE),
                      top_set = ID[which.min(p)], top_name = name[which.min(p)], top_fdr = fdr[which.min(p)]),
                  by = .(method, input, collection = sub(":.*", "", collection))]
summary_dt[, `:=`(cohort = cohort, n_cpgs = length(ranked), p_1.1e7 = sum(ewas$p < 1.1e-7), p_1e5 = sum(ewas$p < 1e-5))]
print(summary_dt)
fwrite(summary_dt, file.path(results_dir, paste0("obj3_", cohort, "_pathway_summary.csv")))
sessionInfo()
