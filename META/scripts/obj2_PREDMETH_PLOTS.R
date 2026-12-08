## META - QQ plots for genetically predicted methylation and CT_harm (r >= 0.5 tier): GTP, DCHS and meta-analysis
## Run after obj2_GTP_PREDMETH.R, obj2_DCHS_PREDMETH.R and obj2_META_PREDMETH.R. PNG (300 dpi) written to META/plots.

rm(list = ls())
gc()

invisible(lapply(c("data.table", "ggplot2"), library, character.only = TRUE))

base      <- "/scratch/brhhay001"
plots_dir <- file.path(base, "META", "plots")
dir.create(plots_dir, showWarnings = FALSE, recursive = TRUE)

an_col   <- c(GTP = "#0072B2", DCHS = "#D55E00", Meta = "#009E73")
an_names <- c(GTP = "GTP (N = 453)", DCHS = "DCHS (N = 91)", Meta = "Meta-analysis")
theme_set(theme_bw(base_size = 14) +
            theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95")))

lambda <- function(p) median(qchisq(p, 1, lower.tail = FALSE)) / qchisq(0.5, 1)

res <- rbindlist(list(
  fread(file.path(base, "GTP", "results", "obj2_gtp_predmeth_CT_harm_r0.5.csv"))[, .(p, analysis = "GTP")],
  fread(file.path(base, "DCHS", "results", "obj2_dchs_predmeth_CT_harm_r0.5.csv"))[, .(p, analysis = "DCHS")],
  fread(file.path(base, "META", "results", "obj2_meta_predmeth_r0.5.csv"))[, .(p = p_meta, analysis = "Meta")]
))[is.finite(p)]
res[, panel := factor(an_names[analysis], levels = an_names)]

pts <- res[order(p), .(analysis, exp = -log10(ppoints(.N)), obs = -log10(p)), by = panel]
band <- res[, {
  n <- .N; i <- seq_len(n)
  .(exp = -log10(ppoints(n)), lo = -log10(qbeta(0.975, i, n - i + 1)), hi = -log10(qbeta(0.025, i, n - i + 1)))
}, by = panel]
labs <- res[, .(n_lab = paste(format(.N, big.mark = ","), "CpGs"), lam_lab = sprintf("lambda == '%.2f'", lambda(p))), by = panel]

p1 <- ggplot(pts, aes(exp, obs)) +
  geom_ribbon(data = band, aes(x = exp, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = "grey85") +
  geom_abline(slope = 1, intercept = 0, colour = "grey40") +
  geom_point(aes(colour = analysis), size = 0.9) +
  geom_text(data = labs, aes(x = 0, y = Inf, label = n_lab), hjust = 0, vjust = 1.5, size = 4) +
  geom_text(data = labs, aes(x = 0, y = Inf, label = lam_lab), parse = TRUE, hjust = 0, vjust = 3.1, size = 4) +
  scale_colour_manual(values = an_col, guide = "none") +
  facet_wrap(~ panel, nrow = 1) +
  labs(x = expression(Expected ~ -log[10](p)), y = expression(Observed ~ -log[10](p)))
ggsave(file.path(plots_dir, "obj2_predmeth_qq.png"), p1, width = 10, height = 4, dpi = 300)

sessionInfo()
