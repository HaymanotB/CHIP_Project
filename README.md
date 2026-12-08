# Biological effects of early adversity in diverse population groups

Analysis scripts for the MSc thesis of Haymanot Berelie Berehan (Division of Human Genetics, University of Cape Town), supervised by A/Prof Shareefa Dalvie and Prof Nikolaos P. Daskalakis.

The thesis compares observed and genotype-predicted DNA methylation in two cohorts of African and African American ancestry women, the Drakenstein Child Health Study (DCHS) and the Grady Trauma Project (GTP), and uses predicted methylation to remove the genetically regulated component before testing associations with childhood adversity. The four objectives are:

1. Evaluate concordance and divergence between observed and predicted methylation, and selection of well-predicted CpGs
2. Determine the relationship between methylation status and childhood trauma exposure
3. Identify biological pathways and functions associatyed with differntially methylated CpG sites
4.Explore whether DNA methylation mediates the relationship between childhood adversity and health outcomes

An additional analysis in DCHS relates top-ranked CpGs to the expression of nearby genes.

## Data

No data are included. Participant-level data stay on the UCT high-performance computing cluster under the data access agreements of each cohort.

- GTP: raw EPIC IDAT files are available from the Gene Expression Omnibus (GSE132203). Phenotype and genotype data are held by the Grady Trauma Project.
- DCHS: methylation, phenotype, genotype and RNA-seq data are available through the Drakenstein Child Health Study data access process.
- Predicted methylation was generated with Understanding Society elastic-net weights.

## Repository layout

```
DCHS/scripts/   cohort-level scripts for DCHS
GTP/scripts/    cohort-level scripts for GTP
META/scripts/   descriptive statistics, meta-analyses and combined figures
```

## Running order

Each cohort is processed separately, and the META scripts are run once both cohorts are complete.

**GTP**

1. `PGCpipeline-1-QualityChecks.R`: sample quality checks on the GEO IDATs
2. `PGCpipeline-2-Preprocessing-Normalization.R`: ssNoob normalisation, sex check, probe and sample QC, cross-reactive probe removal and ComBat
3. `PGCpipeline-3-CellCountsCalculation_forEPIC.R`: cell-type proportions
4. `GTP_setup_load_data.R`: predicted methylation, phenotype, childhood adversity and ancestry
5. `GTP_obs_pred_matching.R`: matching observed and predicted methylation
6. `obj1_GTP.R`: concordance (Objective 1)
7. `obj2_GTP_EWAS.R`, then `obj2_GTP_DMR.R`, `obj2_GTP_POWER.R` and `obj2_GTP_PREDMETH.R` (Objective 2)
8. `obj3_GTP_PATHWAY.R` (Objective 3)
9. `combat_check_GTP.R`: genomic inflation under alternative batch-correction approaches (Table S14)

**DCHS**

The DCHS methylation data were received normalised and quality controlled, so the pipeline starts from batch correction.

1. `DCHS_setup_load_data.R`: predicted methylation for the two genotyping sub-cohorts, phenotype, childhood adversity and ancestry
2. `PGCpipeline-2-Preprocessing-Normalization_SD_part3_2.R`: ComBat
3. `PGCpipeline-3-CellCountsCalculation_forEPIC.R`: cell-type proportions
4. `DCHS_obs_pred_matching.R`: matching observed and predicted methylation
5. `obj1_DCHS.R`: concordance (Objective 1)
6. `obj2_DCHS_EWAS.R`, then `obj2_DCHS_DMR.R`, `obj2_DCHS_POWER.R`, `obj2_DCHS_PREDMETH.R` and `obj2_DCHS_PTSD.R` (Objective 2)
7. `obj3_DCHS_PATHWAY.R` (Objective 3)
8. `obj4_DCHS_MEDIATION.R`, then `obj4_DCHS_PLOTS.R` (Objective 4)
9. `pilot_DCHS_EXPRESSION.R`: methylation and gene expression (additional analysis)

**META**

1. `obj1_DESCRIPTIVES.R`: sample characteristics
2. `obj2_META_EWAS.R`, `obj2_META_DMR.R` and `obj2_META_PREDMETH.R`: fixed-effect meta-analyses
3. `obj2_PLOTS.R` and `obj2_PREDMETH_PLOTS.R`: figures
4. `obj3_META_PATHWAY.R`: pathway analysis of the meta-analysis
5. `TABLES.R`: every table in Part B and Part C, written as CSV files to `META/results/tables`

Most script headers state what must be run first, with the approximate memory use and run time.

## Tables and figures

| Output | Script |
|---|---|
| Part B Tables 1-5; Part C Tables S1-S14 | `META/scripts/TABLES.R` |
| Part B Figures 1-4; Part C Figures S7-S10 | `META/scripts/obj2_PLOTS.R` |
| Part B Figure 5; Part C Figure S11 | `DCHS/scripts/obj4_DCHS_PLOTS.R` |
| Part C Figures S1-S3 | `DCHS/scripts/obj1_DCHS.R` |
| Part C Figures S4-S6 | `GTP/scripts/obj1_GTP.R` |

`TABLES.R` only reformats saved results, so it needs the outputs of the scripts listed above it in the running order, including `combat_check_GTP.R` for Table S14.

## Software

R 4.5 or later. `install_needed_packages.R` installs the CRAN and Bioconductor packages used, including minfi, ewastools, sva, EpiDISH, limma, missMethyl, dmrff, mediation, edgeR and IlluminaHumanMethylationEPICanno.ilm10b4.hg19.

## Acknowledgements

The GTP quality-check and normalisation scripts are adapted from the PGC-PTSD EWAS EPIC QC pipeline (https://github.com/skatrinli/PGC-PTSD-EWAS-EPIC_QC).

## Licence

MIT. See `LICENSE`.
