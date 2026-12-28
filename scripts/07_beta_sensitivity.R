#!/usr/bin/env Rscript
# 07_beta_sensitivity.R — the main grid uses equal positive slopes, which lie along the
# leading eigenvector of the common-factor design and so favour every shrinkage method.
# This run repeats the p = 12 cells with alternating-sign slopes, which lie in the weak
# eigendirections. Emits results/beta_sensitivity_summary.csv.

suppressPackageStartupMessages(library(EstemPMM))
source("R/config.R"); invisible(load_project(verbose = FALSE)); ensure_dirs()

ps <- phase_settings("final"); ps$reps <- as.integer(Sys.getenv("SENS_REPS", "500"))
methods <- c("OLS", "PMM2", "RTE_CV", "RTE_Stable", "PMM2_RTE_CV", "PMM2_RTE_Stable")
g <- make_scenario_grid("final", "asym")
g <- g[g$p == 12 & g$error %in% c("exponential", "normal"), ]
res <- parallel::mclapply(seq_len(nrow(g)), function(i)
  run_mc_scenario(g[i, ], methods, ps, g_mode_spec(), "alternating")$summary,
  mc.cores = min(nrow(g), max(1L, parallel::detectCores() - 2L)), mc.preschedule = FALSE)
out <- do.call(rbind, res); out$beta_pattern <- "alternating"; out$reps_sens <- ps$reps
write_csv_stamped(out, "beta_sensitivity_summary.csv")
