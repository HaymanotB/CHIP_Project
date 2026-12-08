#########################################################################
### PGC Pipeline - Script 3 - Calculate cell type proportions
#########################################################################
#' remove all objects from your workspace
rm(list=ls())
gc()
# path to source file required to install the packages
source("/scratch/brhhay001/GTP/scripts/install_needed_packages.R") # PATH TO SOURCE FILE, this is an example path, change accordingly

#' Install packages if not already installed
need_pkgs <- c("FlowSorted.Blood.EPIC", "EpiDISH")
install_bioconductor_pkgs(pkgs = need_pkgs)

#' Run test
check_installed(pkgs = need_pkgs)

#' Load all packages, if needed
load_pkgs <- c("FlowSorted.Blood.EPIC", "EpiDISH", "data.table", "tibble", "feather")
lapply(load_pkgs, require, character.only = TRUE)

#' This function will calculate the cell proportions and combine it with the phenotype information
#' input: beta values before Combat, phenotype file, reference cell proportions,
#' xcol- column name on which the data should be merged
#' ycol- column name
#' Output: Phenotye information with cell types
estimate_cell_proportion <- function(betavals, phenotyps, cell_prop_ref, xcol, ycol ){
  
  ## Calculate cell types using RPC method
  RPC <- epidish(betavals, as.matrix(cell_prop_ref), method = "RPC")
  
  cellTypes <- as.data.frame(RPC$estF) #RPC count estimates
  
  phen <- merge(phenotyps, cellTypes, by.x = xcol, by.y = ycol, all.x = T)
  
  return(phen)
}

## Load beta values (not ComBAT adjusted beta values, just normalized beta values)
beta <-  fread("GTP_noob_qcd_crossReactiveProbesRemoved.csv", data.table = F)
rownames(beta) <- beta$V1
beta <- beta[,-1]
sum(is.na(beta)) # 172240

# remove missing values

complete_cpgs <- rowSums(is.na(beta)) == 0
beta <- beta[complete_cpgs, ]
sum(is.na(beta)) # it should be = 0

## Load ref dataset shared in the pipeline package
load("IDOLOptimizedCpGs_REF.Rdata")

## Load the phenotype file
GTP_pheno <- read.csv("Pheno_QC.csv")
# Remove columns 4:14
GTP_pheno <- GTP_pheno[, -c(4:14)]
names(GTP_pheno)[1] <- "Methylation_ID"

## Run the function
GTP_pheno <- estimate_cell_proportion(betavals = beta, phenotyps = GTP_pheno, cell_prop_ref = ref, xcol = "SampleID", ycol = 'row.names' )
save(GTP_pheno, file="/scratch/brhhay001/GTP/data/GTP_phenotype.Rdata") # Save the phenotype file with cell types
