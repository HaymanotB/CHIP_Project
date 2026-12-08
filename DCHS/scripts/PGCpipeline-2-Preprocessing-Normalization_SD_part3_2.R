## DCHS - PGC pipeline script 2, Part 3: ComBat for chip and position with no protected variables (mod = NULL).
## Protecting CT_harm inflated the CT_harm EWAS (lambda ~1.7); see combat_check_GTP.R. Samples: women with CT_harm.
## Memory: ~32 GB. Runtime ~30 min.

rm(list = ls())
gc()

invisible(lapply(c("data.table", "sva", "impute", "BiocParallel"), library, character.only = TRUE))

data_dir <- "/scratch/brhhay001/DCHS/data"
setwd(data_dir)

noob_file   <- "DCHS_noob_qcd_crossReactiveProbesRemoved.csv"
combat_file <- "DCHS_noob_qcd_crossReactiveProbesRemoved_combat_CP.Rdata"
stopifnot(!file.exists(combat_file))

########################################################################################################
############# 3) ComBAT normalization to adjust for batch effects (chip and array position) ############
########################################################################################################

beta <- fread(noob_file, data.table = F) # cpgs x samples
row.names(beta) <- beta$V1
beta <- beta[, -1]

# remove missing values
complete_cpgs <- rowSums(is.na(beta)) == 0
beta <- beta[complete_cpgs, ]

phen <- get(load(file.path(data_dir, "DCHS_phenotype.Rdata")))
phen <- as.data.frame(phen)
rownames(phen) <- phen$Methylation_ID
phen <- phen[!is.na(phen$CT_harm), ]

beta <- beta[, colnames(beta) %in% rownames(phen)]
beta <- beta[, order(colnames(beta))]
chip <- substr(names(beta), 1, 12)
position <- substr(names(beta), 14, nchar(names(beta)))
cat("Samples entering ComBat:", ncol(beta), "| CpGs:", nrow(beta), "| chips:", length(unique(chip)), "\n")

## ComBAT does not handle NAs, so we have to impute NAs in the methylation beta matrix
beta <- log((beta / (1 - beta)))
beta.imputed <- impute.knn(as.matrix(beta))
beta.imputed <- beta.imputed$data

rm(beta)
gc()

combat_beta <- ComBat(dat = beta.imputed, mod = NULL, batch = chip, BPPARAM = SerialParam())
combat_beta <- ComBat(dat = combat_beta, mod = NULL, batch = position, BPPARAM = SerialParam())

reversbeta <- 1 / (1 + (1 / exp(combat_beta)))

## We need to put NAs back (from the original matrix) to ComBAT adjusted beta matrix
## We don't want to use imputed beta values for missing data

bmiq <- fread(noob_file, data.table = F)
rownames(bmiq) <- bmiq$V1
bmiq <- bmiq[, -1]
bmiq <- bmiq[complete_cpgs, ]

beta <- as.data.frame(reversbeta)

bmiq <- bmiq[, names(bmiq) %in% names(beta)]
bmiq <- bmiq[, order(names(bmiq))]
beta <- beta[, order(names(beta))]
stopifnot(identical(names(bmiq), names(beta)))

beta[is.na(bmiq)] <- NA
beta[beta >= 0.9999998] <- 0.9999999

save(beta, file = combat_file)
sessionInfo()
