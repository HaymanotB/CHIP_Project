## DCHS - Objective 4 plots, run after obj4_DCHS_MEDIATION.R. PNG (300 dpi) to DCHS/plots.
## (1) Forest plot of the indirect effect (ACME, 95% bootstrap CI) for the 10 top-ranked Objective 2 CpGs.
## (2) Direction check for the literature sets: source-study effect vs the DCHS estimate on the path each set is judged on.

rm(list = ls())
gc()

invisible(lapply(c("data.table", "ggplot2"), library, character.only = TRUE))

base        <- "/scratch/brhhay001"
results_dir <- file.path(base, "DCHS", "results")
plots_dir   <- file.path(base, "DCHS", "plots")
dir.create(plots_dir, showWarnings = FALSE, recursive = TRUE)

theme_set(theme_bw(base_size = 14) +
            theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95")))

top10 <- fread(file.path(results_dir, "obj4_dchs_mediation_top10_bmi.csv"))
top10[, CpG := factor(CpG, levels = top10[order(acme), CpG])]

p1 <- ggplot(top10, aes(acme, CpG)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_linerange(aes(xmin = acme_lower, xmax = acme_upper), linewidth = 0.8, colour = "#0072B2") +
  geom_point(size = 2.5, colour = "#0072B2") +
  labs(x = expression("Indirect effect (ACME) on antenatal BMI, kg/" * m^2 * " (95% bootstrap CI)"), y = NULL)
ggsave(file.path(plots_dir, "obj4_dchs_mediation_forest.png"), p1, width = 8, height = 4.5, dpi = 300)

labels <- c(adversity = "Adversity CpGs (Lussier 2022)\nChildhood trauma to CpG",
            bmi       = "BMI CpGs (Demerath 2015)\nCpG to BMI",
            "Opsasnick 2024" = "Mediator CpGs (Opsasnick 2024)\nindirect effect",
            "Chu 2018"       = "Mediator CpGs (Chu 2018)\nindirect effect")
lit <- rbindlist(lapply(c("adversity", "bmi", "mediator"), function(s)
  fread(file.path(results_dir, paste0("obj4_dchs_mediation_", s, "_bmi.csv")))[, set := s]), fill = TRUE)
lit <- lit[!is.na(source_effect)]
lit[, key := ifelse(set == "mediator", source, set)]
panels <- lit[, .(k = sum(concordant), n = .N), by = key][match(names(labels), key)]
panels[, panel := sprintf("%s\nsame direction %d/%d, sign test p=%.2g", labels[key], k, n,
                          mapply(function(k, n) binom.test(k, n)$p.value, k, n))]
lit[, panel := factor(panels$panel[match(key, panels$key)], levels = panels$panel)]
lit[, nominal := factor(path_p < 0.05, levels = c(FALSE, TRUE), labels = c("p >= 0.05", "p < 0.05"))]

p2 <- ggplot(lit, aes(source_effect, path_est, colour = nominal)) +
  geom_hline(yintercept = 0, colour = "grey40") +
  geom_vline(xintercept = 0, colour = "grey40") +
  geom_point(size = 2.2, alpha = 0.8) +
  scale_colour_manual(values = c("p >= 0.05" = "grey55", "p < 0.05" = "#D55E00"), name = "DCHS") +
  facet_wrap(~ panel, nrow = 2, scales = "free") +
  labs(x = "Effect in source study", y = "DCHS estimate") +
  theme(legend.position = "bottom", strip.text = element_text(size = 11))
ggsave(file.path(plots_dir, "obj4_dchs_literature_direction.png"), p2, width = 10, height = 8.5, dpi = 300)

sessionInfo()
