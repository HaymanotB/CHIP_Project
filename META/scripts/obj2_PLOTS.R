## META - Objective 2 figures for GTP, DCHS and the meta-analysis (Part B Figures 1-4; Part C Figures S7-S10)
## Run after obj2_<cohort>_EWAS.R, obj2_META_EWAS.R and obj2_DCHS_PTSD.R. PNGs (300 dpi) are written to META/plots.

rm(list = ls())
gc()

invisible(lapply(c("data.table", "ggplot2", "IlluminaHumanMethylationEPICanno.ilm10b4.hg19"), library, character.only = TRUE))

base      <- "/scratch/brhhay001"
plots_dir <- file.path(base, "META", "plots")
dir.create(plots_dir, showWarnings = FALSE, recursive = TRUE)

thresholds <- c(r0.5 = 0.5, r0.1 = 0.1)
tier_lab   <- c(all = "All CpGs", r0.1 = "r \u2265 0.1", r0.5 = "r \u2265 0.5")
tier_col   <- c("All CpGs" = "#0072B2", "r \u2265 0.1" = "#E69F00", "r \u2265 0.5" = "#D55E00")
an_col     <- c(GTP = "#0072B2", DCHS = "#D55E00", Meta = "#009E73")
model_lab  <- c(residual = "Primary (residual)", adjusted = "Adjusted", delta = "Delta")
theme_set(theme_bw(base_size = 11) +
            theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95")))

## r for the meta-analysis is the smaller of the two cohorts' r, so "r >= t" means the threshold is met in both
read_r <- function(coh) fread(file.path(base, coh, "results", paste0("obj1_concordance_", tolower(coh), "_perCpG.csv")))[, .(CpG, r = pearson_r)]
r_gtp  <- read_r("GTP")
r_dchs <- read_r("DCHS")

read_model <- function(model) {
  coh <- lapply(c("GTP", "DCHS"), function(coh) {
    d <- fread(file.path(base, coh, "results", paste0("obj2_", tolower(coh), "_", model, "_all.csv")))[is.finite(p), .(CpG, n, df, beta, se, p)]
    merge(d, if (coh == "GTP") r_gtp else r_dchs, by = "CpG", all.x = TRUE)[, analysis := coh]
  })
  m <- fread(file.path(base, "META", "results", paste0("obj2_meta_", model, "_all.csv")))[, .(CpG, beta = beta_meta, se = se_meta, p = p_meta)]
  m <- merge(merge(m, r_gtp, by = "CpG"), r_dchs, by = "CpG", suffixes = c("_gtp", "_dchs"))
  m[, `:=`(r = pmin(r_gtp, r_dchs), n = NA_integer_, df = Inf, analysis = "Meta")]
  out <- rbindlist(c(coh, list(m[, .(CpG, n, df, beta, se, p, r, analysis)])), use.names = TRUE)
  out[, analysis := factor(analysis, levels = c("GTP", "DCHS", "Meta"))][, model := model]
}
res <- rbindlist(lapply(names(model_lab), read_model))

in_tier <- function(d, tr) if (tr == "all") d else d[!is.na(r) & r >= thresholds[[tr]]]
lambda  <- function(p) median(qchisq(p, 1, lower.tail = FALSE)) / qchisq(0.5, 1)
an_names <- c(GTP = "GTP (N = 453)", DCHS = "DCHS (N = 91)", Meta = "Meta-analysis")
res[, panel := factor(an_names[as.character(analysis)], levels = an_names)]

## QQ points per analysis, model and tier, thinned where they overlap; 95% band for the all-CpG tier
qq_points <- function(d) {
  rbindlist(lapply(names(tier_lab), function(tr) {
    x <- in_tier(d, tr)[order(p)]
    unique(data.table(tier = tier_lab[[tr]], exp = round(-log10(ppoints(nrow(x))), 3), obs = round(-log10(x$p), 3)))
  }))
}
qq_band <- function(n) {
  i <- unique(round(exp(seq(0, log(n), length.out = 400))))
  data.table(exp = -log10(ppoints(n)[i]), lo = -log10(qbeta(0.975, i, n - i + 1)), hi = -log10(qbeta(0.025, i, n - i + 1)))
}
qq_labels <- function(d) {
  data.table(label = paste(sapply(rev(names(tier_lab)), function(tr) sprintf("%s: \u03bb = %.2f", tier_lab[[tr]], lambda(in_tier(d, tr)$p))), collapse = "\n"))
}
qq_plot <- function(models) {
  sub <- res[model %in% models]
  pts  <- sub[, qq_points(.SD), by = .(model, panel)]
  band <- sub[, qq_band(.N), by = .(model, panel)]
  labs <- sub[, qq_labels(.SD), by = .(model, panel)]
  for (d in list(pts, band, labs)) d[, model := factor(model_lab[model], levels = model_lab)]
  pts[, tier := factor(tier, levels = tier_lab)]
  ggplot(pts, aes(exp, obs)) +
    geom_ribbon(data = band, aes(x = exp, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = "grey85") +
    geom_abline(slope = 1, intercept = 0, colour = "grey40") +
    geom_hline(yintercept = 5, linetype = "dashed", colour = "grey50") +
    geom_point(aes(colour = tier), size = 0.7) +
    geom_text(data = labs, aes(x = 0, y = Inf, label = label), hjust = 0, vjust = 1.2, size = 3, lineheight = 0.95) +
    scale_colour_manual(values = tier_col, name = NULL) +
    labs(x = expression(Expected ~ -log[10](p)), y = expression(Observed ~ -log[10](p))) +
    theme(legend.position = "bottom")
}

########################################################################################################
############# Figure 1: QQ plots, primary model ########################################################
########################################################################################################

p1 <- qq_plot("residual") + facet_wrap(~ panel, nrow = 1)
ggsave(file.path(plots_dir, "obj2_qq_residual.png"), p1, width = 10, height = 4.2, dpi = 300)

########################################################################################################
############# Figure 2: Manhattan plots, primary model, all CpGs #######################################
########################################################################################################

ann <- as.data.table(getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19))[, .(CpG = Name, chr, pos = as.numeric(pos))]
ann[, chr_n := suppressWarnings(as.integer(sub("chr", "", chr)))][chr == "chrX", chr_n := 23L]
ann <- ann[!is.na(chr_n)]
chr_len <- ann[, .(len = max(pos)), by = chr_n][order(chr_n)][, offset := cumsum(as.numeric(len)) - len]
ann <- merge(ann, chr_len[, .(chr_n, offset)], by = "chr_n")[, bp := pos + offset]
axis_at <- ann[, .(mid = (min(bp) + max(bp)) / 2), by = chr_n][order(chr_n)]
axis_at[, lab := ifelse(chr_n == 23, "X", as.character(chr_n))]

man <- merge(res[model == "residual"], ann[, .(CpG, chr_n, bp)], by = "CpG")
man[, shade := factor(chr_n %% 2)]
bonf <- man[, .(y = -log10(0.05 / .N)), by = panel]
top  <- man[p < 1e-5]
p2 <- ggplot(man, aes(bp, -log10(p))) +
  geom_point(aes(colour = shade), size = 0.35) +
  geom_hline(yintercept = 5, linetype = "dashed", colour = "grey40") +
  geom_hline(data = bonf, aes(yintercept = y), linetype = "dotted", colour = "firebrick") +
  geom_text(data = top, aes(label = CpG, hjust = ifelse(bp < 0.05 * max(man$bp), 0, 0.5)), size = 2.6, vjust = -0.6) +
  scale_colour_manual(values = c("0" = "#0072B2", "1" = "#7FB8D9"), guide = "none") +
  scale_x_continuous(breaks = axis_at$mid, labels = axis_at$lab, expand = c(0.01, 0)) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.15))) +
  facet_wrap(~ panel, ncol = 1) +
  labs(x = "Chromosome", y = expression(-log[10](p))) +
  theme(panel.grid.major.x = element_blank())
ggsave(file.path(plots_dir, "obj2_manhattan_residual.png"), p2, width = 10, height = 7.5, dpi = 300)

########################################################################################################
############# Figure 3: agreement between cohorts, primary model #######################################
########################################################################################################

z <- dcast(res[model == "residual" & analysis != "Meta", .(CpG, analysis, z = beta / se, r)], CpG ~ analysis, value.var = c("z", "r"))
z <- z[is.finite(z_GTP) & is.finite(z_DCHS)][, r_min := pmin(r_GTP, r_DCHS)]
zt <- rbindlist(lapply(names(tier_lab), function(tr) {
  x <- if (tr == "all") z else z[!is.na(r_min) & r_min >= thresholds[[tr]]]
  x[, .(tier = tier_lab[[tr]], z_GTP, z_DCHS)]
}))
zt[, tier := factor(tier, levels = rev(tier_lab))]
zlab <- zt[, .(label = sprintf("%s CpGs\nr = %.3f\nsame direction %.1f%%", format(.N, big.mark = ","),
                               cor(z_GTP, z_DCHS), 100 * mean(sign(z_GTP) == sign(z_DCHS)))), by = tier]
p3 <- ggplot(zt, aes(z_GTP, z_DCHS)) +
  geom_bin_2d(bins = 70) +
  scale_fill_gradient(low = "#C6DBEF", high = "#08306B", trans = "log10", name = "CpGs") +
  geom_hline(yintercept = 0, colour = "grey50") + geom_vline(xintercept = 0, colour = "grey50") +
  geom_text(data = zlab, aes(x = -Inf, y = Inf, label = label), hjust = -0.05, vjust = 1.2, size = 3) +
  facet_wrap(~ tier, nrow = 1) + coord_equal() +
  labs(x = "GTP test statistic (z)", y = "DCHS test statistic (z)")
ggsave(file.path(plots_dir, "obj2_cohort_agreement.png"), p3, width = 10, height = 3.9, dpi = 300)

########################################################################################################
############# Figure 4: power curves, primary model ####################################################
########################################################################################################

power_at <- function(delta, se, df, alpha) {
  tc <- qt(1 - alpha / 2, df)
  pt(delta / se - tc, df) + pt(-delta / se - tc, df)
}
grid <- seq(0, 0.08, by = 0.001)
pw <- res[model == "residual", {
  rbindlist(lapply(names(tier_lab), function(tr) {
    x <- in_tier(.SD, tr)
    alpha <- 0.05 / nrow(x)
    data.table(tier = tier_lab[[tr]], delta = grid * 100,
               pct = sapply(grid, function(g) 100 * mean(power_at(g, x$se, x$df[1], alpha) >= 0.8)))
  }))
}, by = analysis]
pw[, tier := factor(tier, levels = rev(tier_lab))]
p4 <- ggplot(pw, aes(delta, pct, colour = analysis)) +
  geom_vline(xintercept = 1, linetype = "dotted", colour = "grey40") +
  geom_line(linewidth = 0.9) +
  scale_colour_manual(values = an_col, name = NULL, labels = c(GTP = "GTP", DCHS = "DCHS", Meta = "Meta-analysis")) +
  facet_wrap(~ tier, nrow = 1) +
  labs(x = "True difference, exposed minus unexposed (percentage points of methylation)",
       y = "CpGs with 80% power (%)") +
  theme(legend.position = "bottom")
ggsave(file.path(plots_dir, "obj2_power_curves.png"), p4, width = 10, height = 4, dpi = 300)

########################################################################################################
############# Figure S7: QQ plots, sensitivity models ##################################################
########################################################################################################

pS7 <- qq_plot(c("adjusted", "delta")) + facet_grid(model ~ panel)
ggsave(file.path(plots_dir, "obj2_qq_sensitivity.png"), pS7, width = 10, height = 7.5, dpi = 300)

########################################################################################################
############# Figure S8: volcano plots, primary model ##################################################
########################################################################################################

vol <- res[model == "residual"][, tier := ifelse(!is.na(r) & r >= 0.5, "r \u2265 0.5", "Other CpGs")]
vol <- vol[order(tier == "r \u2265 0.5")]
pS8 <- ggplot(vol, aes(beta * 100, -log10(p), colour = tier)) +
  geom_point(size = 0.35, alpha = 0.6) +
  geom_hline(yintercept = 5, linetype = "dashed", colour = "grey40") +
  scale_colour_manual(values = c("Other CpGs" = "grey60", "r \u2265 0.5" = "#D55E00"), name = NULL) +
  facet_wrap(~ panel, nrow = 1, scales = "free_x") +
  labs(x = "Difference, exposed minus unexposed (percentage points of methylation)", y = expression(-log[10](p))) +
  theme(legend.position = "bottom") + guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1)))
ggsave(file.path(plots_dir, "obj2_volcano_residual.png"), pS8, width = 10, height = 4, dpi = 300)

########################################################################################################
############# Figure S9: genomic inflation by model and tier ###########################################
########################################################################################################

lam <- res[, rbindlist(lapply(names(tier_lab), function(tr) data.table(tier = tier_lab[[tr]], lambda = lambda(in_tier(.SD, tr)$p)))),
           by = .(analysis, model)]
lam[, `:=`(tier = factor(tier, levels = rev(tier_lab)), model = factor(model_lab[model], levels = model_lab))]
pS9 <- ggplot(lam, aes(tier, lambda, colour = model, group = model)) +
  geom_hline(yintercept = 1, colour = "grey40") +
  geom_hline(yintercept = 1.1, linetype = "dashed", colour = "grey60") +
  geom_line(linewidth = 0.6) + geom_point(size = 2.2) +
  scale_colour_manual(values = c("#0072B2", "#009E73", "#CC79A7"), name = NULL) +
  facet_wrap(~ analysis, nrow = 1, labeller = as_labeller(c(GTP = "GTP", DCHS = "DCHS", Meta = "Meta-analysis"))) +
  labs(x = "Concordance tier", y = expression(Genomic ~ inflation ~ (lambda))) +
  theme(legend.position = "bottom")
ggsave(file.path(plots_dir, "obj2_lambda_by_tier.png"), pS9, width = 10, height = 4, dpi = 300)

########################################################################################################
############# Figure S10: DCHS PTSD adjustment, primary model ##########################################
########################################################################################################

read_ptsd <- function(s) fread(file.path(base, "DCHS", "results", paste0("obj2_dchs_ptsd_residual_", s, "_all.csv")))[, .(CpG, beta)]
pt_b <- read_ptsd("base")
pt <- rbindlist(list(
  merge(pt_b, read_ptsd("ptsd_broad"), by = "CpG", suffixes = c("_base", "_adj"))[, spec := "Adjusted for PTSD (broad)"],
  merge(pt_b, read_ptsd("ptsd_strict"), by = "CpG", suffixes = c("_base", "_adj"))[, spec := "Adjusted for PTSD (strict)"]
))[is.finite(beta_base) & is.finite(beta_adj)]
ptlab <- pt[, .(label = sprintf("r = %.4f", cor(beta_base, beta_adj))), by = spec]
pS10 <- ggplot(pt, aes(beta_base * 100, beta_adj * 100)) +
  geom_bin_2d(bins = 80) +
  scale_fill_gradient(low = "#C6DBEF", high = "#08306B", trans = "log10", name = "CpGs") +
  geom_abline(slope = 1, intercept = 0, colour = "firebrick", linetype = "dashed") +
  geom_text(data = ptlab, aes(x = -Inf, y = Inf, label = label), hjust = -0.1, vjust = 1.5, size = 3.2) +
  facet_wrap(~ spec, nrow = 1) + coord_equal() +
  theme(panel.spacing = unit(1.2, "lines")) +
  labs(x = "Estimate, base model (percentage points)",
       y = "Estimate, PTSD-adjusted (percentage points)")
ggsave(file.path(plots_dir, "obj2_ptsd_beta_comparison.png"), pS10, width = 9, height = 4.4, dpi = 300)

sessionInfo()
