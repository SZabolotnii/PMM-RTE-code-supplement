#!/usr/bin/env Rscript
# 04_make_tables.R — generate every table (.tex) and figure (.pdf) of the manuscript
# from the stored result CSVs only. Numbers are never edited by hand.

suppressPackageStartupMessages(library(EstemPMM))
source("R/config.R"); invisible(load_project(verbose = FALSE)); ensure_dirs()
rd <- function(f) { p <- file.path(CFG$paths$results, f)
  if (file.exists(p)) read.csv(p, check.names = FALSE) else NULL }

DIST <- c(normal = "Normal", gamma2 = "Gamma", exponential = "Exponential",
          lognormal = "Lognormal", uniform = "Uniform", tn1.5 = "Two-piece normal")
f3 <- function(x) ifelse(is.na(x), "--", sprintf("%.3f", x))
# three significant digits, never in scientific notation
g3 <- function(x) ifelse(is.na(x), "--", formatC(signif(x, 3), format = "fg", digits = 3, flag = "#"))
g3 <- local({ f <- g3; function(x) sub("\\.$", "", f(x)) })

# --- Distributions -----------------------------------------------------------
catalog <- dgp_catalog()
write_csv_stamped(catalog, "theory_factor_catalog.csv")
write_tab("T_distributions.tex", "distributions",
  "Error distributions: standardized cumulants and variance factors.",
  "lrrrrr", "Distribution & $\\gamma_3$ & $\\gamma_4$ & $\\gamma_6$ & $\\omega_2$ & $\\omega_3$",
  with(catalog, paste(DIST[family], f3(gamma3), f3(gamma4), f3(gamma6), f3(g2), f3(g3), sep = " & ")))

# --- Numerical check of the covariance theorem ------------------------------
th <- rd("theorem_check.csv")
if (!is.null(th)) {
  errs <- c("gamma2", "exponential", "uniform", "tn1.5"); ns <- sort(unique(th$n))
  cell <- function(n, e) { d <- th[th$n == n & th$error == e, ]
    paste(f3(d$ratio_base), f3(d$ratio_rte), sep = " & ") }
  rows <- vapply(ns, function(n) paste(c(n, vapply(errs, cell, "", n = n)), collapse = " & "), "")
  om <- vapply(errs, function(e) sprintf("\\multicolumn{2}{c}{%s}", f3(th$omega[th$error == e][1])), "")
  write_tab("T_theorem.tex", "theorem",
    paste("Ratio of the total variance of the slopes, PMM to OLS (columns ``base'') and PMM-RTE",
          "to RTE (columns ``RTE''), against the limit $\\omega_S$ of Theorem~\\ref{thm:cov}.",
          "Fixed design, $p=4$, $\\rho=0.9$, 2000 replications."),
    "rrrrrrrrr",
    c(paste("&", paste(sprintf("\\multicolumn{2}{c}{%s}", c("Gamma, $S=2$", "Exponential, $S=2$",
        "Uniform, $S=3$", "Two-piece, $S=3$")), collapse = " & ")),
      paste("$n$ &", paste(rep("base & RTE", 4), collapse = " & "))),
    c(rows, paste("\\midrule $\\omega_S$ &", paste(om, collapse = " & "))))
}

# --- Parameter estimates, simulation ----------------------------------------
param_rows <- function(cf, methods, labels) {
  cf <- cf[cf$n == 100 & cf$p == 4 & cf$rho == 0.9, ]
  vapply(seq_along(methods), function(i) {
    d <- cf[cf$method == methods[i], ]; d <- d[order(d$term), ]
    paste(c(labels[i], sprintf("%.3f (%.3f)", d$mean, d$sd)), collapse = " & ")
  }, "")
}
ca <- rd("synthetic_asym_coef.csv"); cs <- rd("synthetic_sym_coef.csv")
if (!is.null(ca) && !is.null(cs)) {
  base <- c("OLS", "RTE_CV", "RTE_Stable")
  mm <- function(S) c("OLS", paste0("PMM", S), "RTE_CV", paste0("PMM", S, "_RTE_CV"),
                      "RTE_Stable", paste0("PMM", S, "_RTE_Stable"))
  write_tab("T_params_sim.tex", "paramssim",
    paste("Parameter estimates in the simulation: mean (standard deviation) of each slope over",
          "the replications; $n=100$, $p=4$, $\\rho=0.9$. The true value of every slope is 0.5."),
    "lrrrr", "Estimator & $\\beta_1$ & $\\beta_2$ & $\\beta_3$ & $\\beta_4$",
    c("\\multicolumn{5}{l}{\\emph{Exponential errors, 1000 replications}}",
      param_rows(ca[ca$error == "exponential", ], mm(2), method_label(mm(2))),
      "\\midrule \\multicolumn{5}{l}{\\emph{Uniform errors, 300 replications}}",
      param_rows(cs[cs$error == "uniform", ], mm(3), method_label(mm(3)))))
}

# --- SMSE over the full grid -------------------------------------------------
smse_table <- function(s, methods, errs, file, label, caption, extra = NULL, head_extra = NULL) {
  if (is.null(s)) return(invisible(NULL))
  cells <- unique(s[, c("error", "n", "p", "rho")])
  cells <- cells[order(match(cells$error, errs), cells$n, cells$p, cells$rho), ]
  prev <- ""
  rows <- vapply(seq_len(nrow(cells)), function(i) {
    z <- cells[i, ]
    d <- s[s$error == z$error & s$n == z$n & s$p == z$p & s$rho == z$rho, ]
    v <- d$emse[match(methods, d$method)]
    nm <- if (z$error != prev) DIST[[z$error]] else ""
    sep <- if (z$error != prev && i > 1) "\\midrule " else ""
    prev <<- z$error
    ex <- if (is.null(extra)) NULL else f3(d[[extra]][1])
    paste0(sep, paste(c(nm, z$n, z$p, sprintf("%.2f", z$rho), g3(v), ex), collapse = " & "))
  }, "")
  write_tab(file, label, caption, paste0("lrrr", strrep("r", length(methods) + length(head_extra))),
    paste(c("Errors", "$n$", "$p$", "$\\rho$", method_label(methods), head_extra), collapse = " & "),
    rows, size = "\\scriptsize", fit = TRUE)
}
asym <- rd("synthetic_asym_summary.csv"); sym <- rd("synthetic_sym_summary.csv")
sens <- rd("beta_sensitivity_summary.csv")
m2 <- c("OLS", "PMM2", "RTE_CV", "PMM2_RTE_CV", "RTE_Stable", "PMM2_RTE_Stable")
smse_table(asym, m2, c("exponential", "gamma2", "lognormal", "normal"), "T_smse_asym.tex", "smseasym",
  paste("Scalar mean squared error of the slopes, asymmetric and normal errors, 1000",
        "replications. Last column: share of replications in which the PMM$_2$ iterations were",
        "accepted in Step~3 of Algorithm~\\ref{alg:pmmrte}."), "pmm2_accept_rate", "accepted")
miss <- sym[sym$ok_rate < 1, ]                  # estimators without a result in some replications
stopifnot(all(miss$method == "MLE_TN" & miss$error == "normal" & miss$rho == 0.99))
smse_table(sym, c("OLS", "PMM3", "MLE_TN", "RTE_CV", "PMM3_RTE_CV", "RTE_Stable", "PMM3_RTE_Stable"),
  c("uniform", "tn1.5", "normal"), "T_smse_sym.tex", "smsesym",
  paste0("Scalar mean squared error of the slopes, symmetric errors, 300 replications. For normal ",
         "errors and $\\rho=0.99$, MLE-TN returned no estimate in ",
         paste(sprintf("%.0f\\%% ($p=%d$)", 100 * (1 - miss$ok_rate), miss$p)[order(miss$p)],
               collapse = " and "), " of the replications; its entries use the others."))
smse_table(sens, m2, c("exponential", "normal"), "T_beta_direction.tex", "betadirection",
  paste("Scalar mean squared error of the slopes when the true slopes alternate in sign, $p=12$,",
        "500 replications."))

# --- Real data ---------------------------------------------------------------
rp <- rd("realdata_param_estimates.csv")
if (!is.null(rp)) {
  mt <- m2[m2 %in% rp$method]; terms <- rp$term[rp$method == "OLS"]
  rows <- vapply(terms, function(tt) paste(c(tt, vapply(mt, function(m) {
    d <- rp[rp$method == m & rp$term == tt, ]; sub("^-", "$-$", sprintf("%.2f (%.2f)", d$estimate, d$se)) }, "")),
    collapse = " & "), "")
  write_tab("T_params_real.tex", "paramsreal",
    paste("Remifentanil data: estimated slopes (bootstrap standard errors, 500 samples) for the",
          "standardized predictors."),
    paste0("l", strrep("r", length(mt))), paste(c("Predictor", method_label(mt)), collapse = " & "),
    rows, size = "\\footnotesize", fit = TRUE)
}
rs <- rd("realdata_method_summary.csv"); dg <- rd("realdata_diagnostics.csv")
if (!is.null(rs)) {
  DS <- c(remifentanil_conc = "Remifentanil", college_expend = "College",
          instinnovation_value = "InstInnovation")
  DS <- DS[order(match(names(DS), c("college_expend", "instinnovation_value", "remifentanil_conc")))]
  rows <- character(0)
  mt <- c("PMM2", "RTE_CV", "PMM2_RTE_CV", "RTE_Stable", "PMM2_RTE_Stable")
  for (ds in names(DS)) for (sc in c("raw", "log1p")) {
    d <- rs[rs$dataset_id == ds & rs$scale == sc, ]; q <- dg[dg$dataset_id == ds & dg$scale == sc, ]
    rel <- function(col, f) f(d[[col]][match(mt, d$method)] / d[[col]][d$method == "OLS"])
    first <- c(DS[[ds]], if (sc == "raw") "$y$" else "$\\log(1+y)$", sprintf("%.2f", q$gamma3),
      sprintf("%.1f", q$gamma4), if (q$dispatch == "OLS") "OLS" else method_label(q$dispatch),
      if (is.na(q$pmm2_accept_rate)) "--" else sprintf("%.2f", q$pmm2_accept_rate))
    rows <- c(rows, paste(c(first, "variance", rel("slope_var_trace", g3)), collapse = " & "),
      paste(c(rep("", 6), "RMSE", rel("rmse_original", f3)), collapse = " & "))
  }
  write_tab("T_real_stability.tex", "realdata",
    paste("Real data, 120 random splits. ``Variance'': total variance of the slopes over the",
          "splits; ``RMSE'': median test RMSE; both relative to OLS. ``Base'': estimator selected",
          "in Step~1 of Algorithm~\\ref{alg:pmmrte}; ``Accepted'': share of splits in which the",
          "PMM$_2$ iterations were accepted in Step~3."),
    "llrrlrlrrrrr",
    paste(c("Data & Response & $\\hat\\gamma_3$ & $\\hat\\gamma_4$ & Base & Accepted & ",
            method_label(mt)), collapse = " & "), rows, size = "\\footnotesize", fit = TRUE)
}

# --- Figures -----------------------------------------------------------------
fig1 <- emit_eigen_curve()
utils::write.csv(fig1, file.path(CFG$paths$figures, "fig1_eigen_shrinkage.csv"), row.names = FALSE)
p1 <- file.path(CFG$paths$figures, "fig1_eigen_shrinkage.pdf")
grDevices::cairo_pdf(p1, width = 6, height = 3.6); graphics::par(mar = c(4, 4.2, 0.5, 0.5))
plot(NA, xlim = range(fig1$lambda), ylim = c(0, 1.05), log = "x", las = 1,
     xlab = expression("eigenvalue " * lambda[j]), ylab = expression("shrinkage factor " * s[j](k)))
kg <- unique(fig1[, c("k", "g")])
for (i in seq_len(nrow(kg))) {
  d <- fig1[fig1$k == kg$k[i] & fig1$g == kg$g[i], ]; lines(d$lambda, d$s, lty = i, lwd = 2)
}
legend("bottomright", legend = sprintf("k = %.2g, g(k) = %.2g", kg$k, kg$g),
       lty = seq_len(nrow(kg)), lwd = 2, bty = "n", cex = 0.9)
invisible(grDevices::dev.off())

if (!is.null(asym)) emit_forest_pdf(asym, m2, "PMM2_RTE_Stable",
  c("exponential", "gamma2", "lognormal", "normal"), "fig_asym_forest.pdf", DIST)
if (!is.null(sym)) emit_forest_pdf(sym,
  c("OLS", "PMM3", "MLE_TN", "RTE_CV", "PMM3_RTE_CV", "RTE_Stable", "PMM3_RTE_Stable"),
  "PMM3_RTE_Stable", c("uniform", "tn1.5", "normal"), "fig_sym_forest.pdf", DIST)
cat("[04] tables + figures written.\n")
