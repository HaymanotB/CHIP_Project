# =============================================================================
# DCHS Objective 1: Concordance between observed and genotype-predicted
# DNA methylation (see references/analysis-protocol.md section 2)
#
# Input:  results/obj1_dchs_matched_obs_pred.rds
#         (produced by DCHS_obs_pred_matching.R; CpG x sample matrices,
#          already matched on both margins, order verified there)
#
# Observed  = ComBat-adjusted (chip/position batch, no protected variables) beta
#             values, bounded 0-1 (QC-confirmed range 0.0029-0.9959)
# Predicted = Understanding Society genotype-predicted methylation,
#             NOT bounded to 0-1 (QC-confirmed range -1.2448 to 2.4601)
#
# SCALE-HANDLING DECISION (stated explicitly per protocol requirement):
# Pearson and Spearman correlation are invariant to the affine/monotonic
# rescaling difference between the two measures, so both are computed on the
# native (unscaled) values. Bland-Altman agreement and ICC are NOT
# scale-invariant, so both are computed on per-CpG z-scored (mean 0, SD 1
# across samples) observed and predicted values instead. This means the
# BA/ICC results describe standardized/relative agreement across samples,
# not agreement in absolute methylation units -- keep that distinction when
# writing this up.
#
# Expected cost: two ~90MB CpG x sample matrices plus z-scored copies
# (~350MB total), and two loops of ~122k iterations (correlation, then ICC).
# This runs comfortably in a standard interactive session; no need to
# request extra memory for this step.
#
# CONFIRMED RUN (2026-09-16): executed on HPC, outputs synced back via rsync
# and numerically validated -- N=91 samples, 122,166 CpGs; per-CpG Pearson
# mean r=0.105 (median 0.076); ICC(z-scored) mean=0.106 (median 0.077);
# 5,130 CpGs retained at r>=0.5 (4.2%).
# =============================================================================

library(data.table)
library(ggplot2)
library(irr)

results_dir <- "/scratch/brhhay001/DCHS/results"
plots_dir   <- "/scratch/brhhay001/DCHS/plots"
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(plots_dir,   showWarnings = FALSE, recursive = TRUE)

matched <- readRDS(file.path(results_dir, "obj1_dchs_matched_obs_pred.rds"))
obs  <- matched$obs
pred <- matched$pred
rm(matched); gc()

stopifnot(
  "obs/pred dims differ"  = identical(dim(obs), dim(pred)),
  "sample order mismatch" = identical(colnames(obs), colnames(pred)),
  "CpG order mismatch"    = identical(rownames(obs),  rownames(pred))
)

n_cpgs    <- nrow(obs)
n_samples <- ncol(obs)
cat("Analytic set:", n_cpgs, "CpGs x", n_samples, "samples\n")

# =============================================================================
# 1. Per-CpG correlation across samples -- PRIMARY unit of analysis
# =============================================================================

per_cpg_n <- vapply(seq_len(n_cpgs), function(i) sum(!is.na(obs[i, ]) & !is.na(pred[i, ])), integer(1))

pearson_r <- vapply(seq_len(n_cpgs), function(i) {
  if (per_cpg_n[i] < 3) return(NA_real_)
  cor(obs[i, ], pred[i, ], method = "pearson", use = "complete.obs")
}, numeric(1))

spearman_r <- vapply(seq_len(n_cpgs), function(i) {
  if (per_cpg_n[i] < 3) return(NA_real_)
  cor(obs[i, ], pred[i, ], method = "spearman", use = "complete.obs")
}, numeric(1))

per_cpg_results <- data.table(
  CpG        = rownames(obs),
  n          = per_cpg_n,
  pearson_r  = pearson_r,
  spearman_r = spearman_r
)

summarise_dist <- function(x) {
  q <- quantile(x, probs = c(0, .1, .25, .5, .75, .9, 1), na.rm = TRUE)
  data.table(n_na = sum(is.na(x)), mean = mean(x, na.rm = TRUE), sd = sd(x, na.rm = TRUE),
             min = q[1], p10 = q[2], p25 = q[3], median = q[4], p75 = q[5], p90 = q[6], max = q[7])
}
dist_summary <- rbind(
  cbind(metric = "pearson_r",  summarise_dist(per_cpg_results$pearson_r)),
  cbind(metric = "spearman_r", summarise_dist(per_cpg_results$spearman_r))
)
write.csv(dist_summary, file.path(results_dir, "obj1_concordance_dchs_perCpG_distribution_summary.csv"), row.names = FALSE)
print(dist_summary)

# =============================================================================
# 2. Per-sample correlation across CpGs -- SECONDARY unit of analysis.
#    This is a different question from (1): how well prediction tracks one
#    person's profile across CpGs, vs. how well it tracks one CpG across
#    people. Reported separately so the two are never conflated.
# =============================================================================

per_sample_pearson <- vapply(seq_len(n_samples), function(j) {
  cor(obs[, j], pred[, j], method = "pearson", use = "complete.obs")
}, numeric(1))

per_sample_results <- data.table(
  Methylation_ID       = colnames(obs),
  pearson_r_acrossCpGs = per_sample_pearson
)
write.csv(per_sample_results, file.path(results_dir, "obj1_concordance_dchs_perSample.csv"), row.names = FALSE)

# =============================================================================
# 3. Distribution plot -- per-CpG Pearson r (the full distribution, not just
#    the summary statistic: a high median can coexist with many near-zero CpGs)
# =============================================================================

p_hist <- ggplot(per_cpg_results, aes(x = pearson_r)) +
  geom_histogram(bins = 100, fill = "steelblue", color = "white") +
  geom_vline(xintercept = median(per_cpg_results$pearson_r, na.rm = TRUE), color = "red", linetype = "dashed") +
  labs(x = "Pearson r (per CpG, across samples)", y = "Number of CpGs") +
  theme_bw()
ggsave(file.path(plots_dir, "obj1_dchs_pearson_r_histogram.png"), p_hist, width = 7, height = 5, dpi = 300)

# =============================================================================
# 4. Scatterplot -- mean methylation per CpG (unit of analysis: per-CpG,
#    summarised across samples)
# =============================================================================

scatter_df <- data.table(
  CpG       = rownames(obs),
  observed  = rowMeans(obs,  na.rm = TRUE),
  predicted = rowMeans(pred, na.rm = TRUE)
)
p_scatter <- ggplot(scatter_df, aes(x = predicted, y = observed)) +
  geom_point(alpha = 0.1, size = 0.5) +
  geom_smooth(method = "lm", color = "red", se = FALSE) +
  labs(x = "Predicted methylation (native scale, not bounded 0-1)", y = "Observed beta value") +
  theme_bw()
ggsave(file.path(plots_dir, "obj1_dchs_scatter_meanCpG.png"), p_scatter, width = 7, height = 5, dpi = 300)

# =============================================================================
# 5. Bland-Altman -- per-CpG z-scored (see scale-handling note at top)
#
# NOTE: a per-CpG rowMeans() of the z-scored mean/diff is mathematically
# degenerate here -- z-scoring per CpG across samples already forces every
# row's mean to exactly 0, so averaging across samples again collapses every
# CpG to ~0 (floating-point noise), not a real result. This computes bias and
# 95% limits of agreement from every individual (sample, CpG) paired z-scored
# value directly instead, which is the standard Bland-Altman output (one
# overall bias/LOA for the matched dataset), and plots a random subsample of
# those pairs.
# =============================================================================

obs_z  <- t(scale(t(obs)))
pred_z <- t(scale(t(pred)))

diff_mat <- obs_z - pred_z
mean_mat <- (obs_z + pred_z) / 2

loa_mid <- mean(diff_mat, na.rm = TRUE)
loa_sd  <- sd(diff_mat,   na.rm = TRUE)
n_pairs <- sum(!is.na(diff_mat))
cat("DCHS Bland-Altman -- bias:", round(loa_mid, 5), " | 95% LOA:",
    round(loa_mid - 1.96 * loa_sd, 5), "to", round(loa_mid + 1.96 * loa_sd, 5),
    " | n pairs:", n_pairs, "\n")

write.csv(
  data.frame(bias = loa_mid, sd_diff = loa_sd,
             loa_lower = loa_mid - 1.96 * loa_sd, loa_upper = loa_mid + 1.96 * loa_sd,
             n_pairs = n_pairs),
  file.path(results_dir, "obj1_concordance_dchs_blandaltman_summary.csv"),
  row.names = FALSE
)

set.seed(42)
n_total_pairs <- length(diff_mat)
n_plot        <- min(300000, n_total_pairs)
plot_idx      <- sample(seq_len(n_total_pairs), n_plot)
bland_df <- data.frame(mean = as.vector(mean_mat)[plot_idx], diff = as.vector(diff_mat)[plot_idx])
bland_df <- bland_df[stats::complete.cases(bland_df), ]

p_ba <- ggplot(bland_df, aes(x = mean, y = diff)) +
  geom_point(alpha = 0.05, size = 0.4, color = "steelblue") +
  geom_hline(yintercept = loa_mid, color = "red", linetype = "dashed") +
  geom_hline(yintercept = loa_mid + 1.96 * loa_sd, color = "orange", linetype = "dashed") +
  geom_hline(yintercept = loa_mid - 1.96 * loa_sd, color = "orange", linetype = "dashed") +
  labs(x = "Mean of standardized observed & predicted", y = "Difference (standardized obs - pred)") +
  theme_bw()
ggsave(file.path(plots_dir, "obj1_dchs_blandaltman_zscored.png"), p_ba, width = 7, height = 5, dpi = 300)

# =============================================================================
# 6. ICC per CpG (z-scored, two-way agreement) -- same scale caveat as BA
# =============================================================================

icc_vals <- vapply(seq_len(n_cpgs), function(i) {
  df_icc <- data.frame(obs = obs_z[i, ], pred = pred_z[i, ])
  if (sum(complete.cases(df_icc)) < 3) return(NA_real_)
  tryCatch(icc(df_icc, model = "twoway", type = "agreement", unit = "single")$value,
           error = function(e) NA_real_)
}, numeric(1))

per_cpg_results[, icc_zscored := icc_vals]
write.csv(per_cpg_results, file.path(results_dir, "obj1_concordance_dchs_perCpG.csv"), row.names = FALSE)

cat("ICC (z-scored) -- mean:", round(mean(icc_vals, na.rm = TRUE), 3),
    " median:", round(median(icc_vals, na.rm = TRUE), 3), "\n")

rm(obs_z, pred_z); gc()

# =============================================================================
# 7. Threshold table -- CpGs retained at various Pearson r cutoffs
# =============================================================================

thresholds <- c(0.1, 0.3, 0.5, 0.6, 0.7, 0.75, 0.8, 0.9)
threshold_summary <- data.table(
  cutoff        = paste0("pearson_r >= ", thresholds),
  cpgs_retained = sapply(thresholds, function(t) sum(per_cpg_results$pearson_r >= t, na.rm = TRUE))
)
threshold_summary[, pct_of_total := round(100 * cpgs_retained / n_cpgs, 1)]
write.csv(threshold_summary, file.path(results_dir, "obj1_concordance_dchs_thresholds.csv"), row.names = FALSE)
print(threshold_summary)

well_predicted <- per_cpg_results[pearson_r >= 0.5]
write.csv(well_predicted, file.path(results_dir, "obj1_concordance_dchs_wellpredicted_r0.5.csv"), row.names = FALSE)
writeLines(well_predicted$CpG, file.path(results_dir, "obj1_concordance_dchs_wellpredicted_cpg_ids_r0.5.txt"))
cat("Well-predicted CpGs (pearson_r >= 0.5):", nrow(well_predicted), "of", n_cpgs,
    sprintf("(%.1f%%)\n", 100 * nrow(well_predicted) / n_cpgs))

# =============================================================================
# 8. Interpretive notes required by protocol (not a footnote -- carried
#    through into any write-up of these results)
# =============================================================================

notes <- c(
  "DCHS Objective 1 concordance -- interpretive notes",
  paste("Analytic N:", n_samples, "samples,", n_cpgs, "matched CpGs"),
  "",
  "Scale handling: Pearson/Spearman computed on native scales (both are",
  "invariant to the affine/monotonic difference between bounded observed beta",
  "values and unbounded predicted values). Bland-Altman and ICC are computed",
  "on per-CpG z-scored values because those methods are not scale-invariant;",
  "results from them describe standardized/relative agreement, not agreement",
  "in absolute methylation units.",
  "",
  "High correlation at a CpG does not establish biological equivalence between",
  "observed and predicted methylation. The prediction model captures the",
  "genetically determined component of methylation; agreement is expected to",
  "be highest at CpGs under strong local genetic control (meQTLs) and poor",
  "elsewhere -- that split is itself a finding, not noise to filter out.",
  "",
  "Ancestry caveat (bears directly on this research question, per the thesis",
  "proposal): the Understanding Society / ARIES prediction models used here",
  "were trained predominantly in European-ancestry cohorts. DCHS is an",
  "African-ancestry (Drakenstein, South Africa) cohort. Differing LD structure",
  "and allele frequencies mean the genetic component captured by the model is",
  "not the same quantity across populations -- lower or more variable",
  "concordance here is an expected consequence of ancestry mismatch between",
  "training and application samples, not necessarily a data-quality problem."
)
writeLines(notes, file.path(results_dir, "obj1_concordance_dchs_notes.txt"))

sessionInfo()
cat("\nAll Objective 1 DCHS concordance outputs written to:\n  ", results_dir, "\n  ", plots_dir, "\n")
