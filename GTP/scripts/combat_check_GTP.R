## GTP: genomic inflation of the CT_harm EWAS by batch-correction option and covariate set
## Batch options: A = ComBat with CT_harm protected, B = ComBat with nothing protected (used in the thesis),
## D = no ComBat with chip + position in the model, F = no batch correction.
## Memory: ~32 GB. Runtime ~2-3 h.

rm(list = ls())
gc()

library(sva)
library(data.table)
set.seed(2026)

data_dir    <- "/scratch/brhhay001/GTP/data"
results_dir <- "/scratch/brhhay001/GTP/results"

cpgs <- fread(file.path(results_dir, "obj1_concordance_gtp_perCpG.csv"), select = "CpG")$CpG

noob <- fread(file.path(data_dir, "GTP_noob_qcd_crossReactiveProbesRemoved.csv"), data.table = FALSE)
rownames(noob) <- noob$V1
noob <- as.matrix(noob[rownames(noob) %in% cpgs, -1])

phen <- as.data.frame(get(load(file.path(data_dir, "GTP_phenotype.Rdata"))))
rownames(phen) <- phen$Methylation_ID
ids  <- sort(intersect(colnames(noob), phen$Methylation_ID[!is.na(phen$CT_harm)]))
noob <- noob[, ids]
phen <- phen[ids, ]
noob <- noob[rowSums(is.na(noob)) == 0, ]

chip <- substr(colnames(noob), 1, 12)
pos  <- substr(colnames(noob), 14, 19)

pcs   <- paste0("PC", 1:5)
cells <- c("CD8T", "CD4T", "NK", "Bcell", "Mono")
anc   <- c("europe", "oceania", "americas", "cs_asia", "e_asia")
covsets <- list(
  none                  = character(0),
  age                   = "Age",
  age_PC1_5             = c("Age", pcs),
  age_cells             = c("Age", cells),
  age_ancestry          = c("Age", anc),
  age_cells_ancestry    = c("Age", cells, anc),
  age_PC1_4_cells       = c("Age", pcs[1:4], cells),
  age_PC1_5_cells       = c("Age", pcs, cells),
  age_PC1_5_cells_ancestry = c("Age", pcs, cells, anc),
  age_PC1_5_cells_methPC1_5 = c("Age", pcs, cells, paste0("mPC", 1:5))
)

cc <- complete.cases(phen[, c("CT_harm", unique(unlist(covsets[-length(covsets)])))])
cat("ComBat samples:", ncol(noob), "| CpGs:", nrow(noob), "| EWAS N:", sum(cc),
    "| chips:", length(unique(chip)), "| single-sample chips:", sum(table(chip) == 1), "\n")

M  <- log(noob / (1 - noob))
ct <- phen$CT_harm
batchdf <- droplevels(data.frame(chip = factor(chip), pos = factor(pos))[cc, ])

combat2 <- function(mod) {
  a <- ComBat(M, batch = chip, mod = mod)
  b <- ComBat(a, batch = pos, mod = mod)
  1 / (1 + exp(-b))
}

meth_pcs <- function(B) {
  Y <- t(B[, cc])
  Y <- Y[, order(-apply(Y, 2, var))[1:20000]]
  pc <- prcomp(Y, center = TRUE, scale. = FALSE)$x[, 1:5]
  colnames(pc) <- paste0("mPC", 1:5)
  pc
}

ewas <- function(B, ctv, covs, mpc, batch = NULL) {
  d <- phen[cc, setdiff(covs, colnames(mpc)), drop = FALSE]
  if (any(covs %in% colnames(mpc))) d <- cbind(d, mpc)
  if (!is.null(batch)) d <- cbind(d, batch)
  Xo <- if (ncol(d) > 0) model.matrix(~ ., data = d) else matrix(1, sum(cc), 1)
  qo <- qr(Xo)                                   # tolerates aliased columns (e.g. single-sample chips)
  e  <- qr.resid(qo, as.numeric(ctv))
  Yr <- qr.resid(qo, t(B[, cc]))
  See <- sum(e^2)
  b  <- colSums(e * Yr) / See
  df <- nrow(Xo) - qo$rank - 1
  s2 <- (colSums(Yr^2) - b^2 * See) / df
  t  <- b / sqrt(s2 / See)
  p  <- 2 * pt(-abs(t), df)
  c(df = df, lambda = median(qchisq(p, 1, lower.tail = FALSE)) / qchisq(0.5, 1),
    median_t = median(t), frac_pos = mean(t > 0), fdr_hits = sum(p.adjust(p, "BH") < 0.05))
}

grid <- function(B, ctv, batch = NULL) {
  mpc <- meth_pcs(B)
  t(sapply(covsets, function(cv) ewas(B, ctv, cv, mpc, batch)))
}

data_B <- combat2(NULL)
runs <- list(
  A_combat_protect_CT  = list(B = combat2(model.matrix(~ factor(ct))), batch = NULL),
  B_combat_no_protect  = list(B = data_B, batch = NULL),
  D_no_combat_chip_pos = list(B = noob, batch = batchdf),
  F_no_combat_no_batch = list(B = noob, batch = NULL)
)

res <- rbindlist(lapply(names(runs), function(o) {
  r <- grid(runs[[o]]$B, ct[cc], runs[[o]]$batch)
  data.table(option = o, covariates = rownames(r), r)
}))

perm_A <- replicate(3, {
  pc <- sample(ct)
  grid(combat2(model.matrix(~ factor(pc))), pc[cc])[, "lambda"]
})
perm_other <- lapply(c("B_combat_no_protect", "D_no_combat_chip_pos", "F_no_combat_no_batch"), function(o)
  replicate(10, grid(runs[[o]]$B, sample(ct[cc]), runs[[o]]$batch)[, "lambda"]))
perm <- cbind(A_combat_protect_CT = rowMeans(perm_A), sapply(perm_other, rowMeans))
colnames(perm)[2:4] <- c("B_combat_no_protect", "D_no_combat_chip_pos", "F_no_combat_no_batch")
res[, perm_lambda_mean := perm[cbind(covariates, option)]]

print(res[, .(option, covariates, df, lambda = round(lambda, 3), perm_lambda = round(perm_lambda_mean, 3),
              median_t = round(median_t, 3), frac_pos = round(frac_pos, 3), fdr_hits)])
fwrite(res, file.path(results_dir, "combat_check_GTP.csv"))
