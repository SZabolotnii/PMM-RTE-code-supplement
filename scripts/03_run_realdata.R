#!/usr/bin/env Rscript
# 03_run_realdata.R — SPEC Block E (real-data coefficient-stability, supporting
# evidence) + Block D (Portland/Hald illustrative). Reads data/raw CSVs.
# Env: REALDATA_REPS (default 120), G_MODE (default deployable).
# Emits (results/): realdata_results.csv, realdata_coefficients.csv,
#   realdata_summary.csv, realdata_ratio_summary.csv, portland_diag.csv,
#   realdata_report.md.

suppressPackageStartupMessages(library(EstemPMM))
source("R/config.R"); invisible(load_project(verbose = FALSE)); ensure_dirs()

reps      <- as.integer(Sys.getenv("REALDATA_REPS", "120"))
B_boot    <- as.integer(Sys.getenv("REALDATA_B", "80"))
seed      <- CFG$seed_base
g_spec    <- g_mode_spec()
set.seed(seed)
DATA_RAW  <- CFG$paths$data_raw

load_local <- function(f) {
  path <- file.path(DATA_RAW, f)
  if (!file.exists(path)) stop("Missing dataset: ", path, call. = FALSE)
  read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
}

candidate_specs <- function() list(
  list(id = "college_expend", label = "ISLR2::College / Expend",
       data = load_local("ISLR2_College.csv"),
       formula = Expend ~ Apps + Accept + Enroll + Top10perc + Top25perc +
         F.Undergrad + P.Undergrad + Outstate + Room.Board + Books +
         Personal + PhD + Terminal + S.F.Ratio + perc.alumni + Grad.Rate),
  list(id = "remifentanil_conc", label = "nlme::Remifentanil / conc",
       data = load_local("nlme_Remifentanil.csv"),
       formula = conc ~ Time + Rate + Amt + Age + Wt + Ht + LBM + BSA),
  list(id = "instinnovation_value", label = "sandwich::InstInnovation / value",
       data = load_local("sandwich_InstInnovation.csv"),
       formula = value ~ cites + patents + precites + randd + sales + employment +
         capital + competition + competition4 + acompetition + tobinq +
         institutions + dedicated + transient + quasiindexed))

make_model_frame <- function(spec, scale_name) {
  mf <- model.frame(spec$formula, data = spec$data, na.action = na.omit)
  yname <- names(mf)[1]; yraw <- mf[[yname]]
  if (scale_name == "log1p") {
    if (any(yraw <= -1, na.rm = TRUE)) return(NULL)
    mf[[yname]] <- log1p(yraw)
  }
  attr(mf, "y_raw") <- yraw; mf
}

standardize_split <- function(train_mf, test_mf, formula) {
  Xtr <- model.matrix(formula, train_mf); Xte <- model.matrix(formula, test_mf)
  yname <- names(train_mf)[1]
  cols <- setdiff(colnames(Xtr), "(Intercept)")
  ctr <- colMeans(Xtr[, cols, drop = FALSE]); sds <- apply(Xtr[, cols, drop = FALSE], 2, sd)
  keep <- is.finite(sds) & sds > 1e-12; cols <- cols[keep]; ctr <- ctr[keep]; sds <- sds[keep]
  scal <- function(X) sweep(sweep(X[, cols, drop = FALSE], 2, ctr, "-"), 2, sds, "/")
  list(x_train = scal(Xtr), y_train = train_mf[[yname]],
       x_test = scal(Xte), y_test = test_mf[[yname]], terms = cols)
}

run_dataset <- function(spec, scale_name) {
  mf <- make_model_frame(spec, scale_name); if (is.null(mf)) return(NULL)
  y_raw <- attr(mf, "y_raw"); n <- nrow(mf); yname <- names(mf)[1]
  diag_fit <- lm(spec$formula, data = mf)
  res_full <- residuals(diag_fit)
  gf <- residual_g_factors(res_full)
  Xd <- model.matrix(spec$formula, data = mf)
  Xs <- scale(Xd[, colnames(Xd) != "(Intercept)", drop = FALSE])
  cond <- kappa(Xs, exact = TRUE)
  # eigen-spectrum of the standardized slope Gram (referee diagnostic) ---------
  evals <- sort(eigen(crossprod(Xs) / nrow(Xs), symmetric = TRUE,
                      only.values = TRUE)$values, decreasing = TRUE)
  lambda_max <- evals[1]; lambda_min <- evals[length(evals)]
  # bootstrap CI for the residual platykurtosis g3 (cumulant-estimation noise) --
  set.seed(seed + 777L)
  g3_boot <- vapply(seq_len(500L), function(b) {
    rb <- sample(res_full, length(res_full), replace = TRUE)
    suppressWarnings(residual_g_factors(rb)$g3)
  }, numeric(1))
  g3_ci <- stats::quantile(g3_boot, c(0.025, 0.975), na.rm = TRUE)
  disp <- dispatch_base(res_full, n)

  # Only the base selected by the dispatch rule is run; where OLS is selected, PMM-RTE
  # coincides with RTE by construction.
  pmm <- disp$base != "OLS"
  methods <- c("OLS", if (pmm) disp$base, "RTE_CV", "RTE_Stable",
               if (pmm) paste0(disp$base, c("_RTE_CV", "_RTE_Stable")))
  specs <- lapply(methods, method_spec); names(specs) <- methods
  res_rows <- list(); coef_rows <- list(); ri <- 0L; ci <- 0L

  for (r in seq_len(reps)) {
    set.seed(seed + r)
    tr_idx <- sample.int(n, floor(0.80 * n)); te_idx <- setdiff(seq_len(n), tr_idx)
    tr_mf <- mf[tr_idx, , drop = FALSE]; te_mf <- mf[te_idx, , drop = FALSE]
    sp <- standardize_split(tr_mf, te_mf, spec$formula)
    x_tr <- sp$x_train; y_tr <- sp$y_train; x_te <- sp$x_test
    yraw_te <- y_raw[te_idx]
    ni <- floor(CFG$inner_frac * nrow(x_tr)); inn <- sample.int(nrow(x_tr), ni)
    xin <- x_tr[inn, , drop = FALSE]; yin <- y_tr[inn]
    xva <- x_tr[-inn, , drop = FALSE]; yva <- y_tr[-inn]
    bases <- unique(c("OLS", disp$base))
    bc <- setNames(lapply(bases, function(b) boot_base_coefs(b, xin, yin, B_boot)), bases)
    for (m in methods) {
      s <- specs[[m]]
      tune <- tune_method(s, xin, yin, xva, yva, g_spec, B_boot, CFG$delta_main,
                          boot_coefs = bc[[s$base]])
      co <- fit_final(s, x_tr, y_tr, tune)
      pred_model <- if (anyNA(co)) rep(NA_real_, length(te_idx)) else predict_coef(x_te, co)
      pred_orig  <- if (scale_name == "log1p") expm1(pred_model) else pred_model
      ri <- ri + 1L
      res_rows[[ri]] <- data.frame(
        dataset_id = spec$id, dataset = spec$label, scale = scale_name, rep = r,
        method = m, n_total = n, rmse_original = rmse(yraw_te, pred_orig),
        mae_original = mae(yraw_te, pred_orig), selected_k = tune$k,
        selected_g = tune$g, boundary_hit = tune$boundary_hit, ok = !anyNA(co),
        accepted = if (m == "PMM2") isTRUE(attr(co, "pmm2_accepted")) else NA,
        stringsAsFactors = FALSE)
      if (!anyNA(co)) for (j in seq_along(sp$terms)) {
        ci <- ci + 1L
        coef_rows[[ci]] <- data.frame(dataset_id = spec$id, scale = scale_name, rep = r,
          method = m, term = sp$terms[j], estimate = co[j + 1L], stringsAsFactors = FALSE)
      }
    }
  }
  list(results = do.call(rbind, res_rows), coefs = do.call(rbind, coef_rows),
       diag = data.frame(dataset_id = spec$id, dataset = spec$label, scale = scale_name,
         n = n, cond = cond, lambda_max = lambda_max, lambda_min = lambda_min,
         gamma3 = gf$gamma3, gamma4 = gf$gamma4, g2 = gf$g2, g3 = gf$g3,
         g3_lo = unname(g3_ci[1]), g3_hi = unname(g3_ci[2]),
         dispatch = disp$base, dispatch_status = disp$status,
         stringsAsFactors = FALSE))
}

cat(sprintf("[03] real-data | reps=%d B=%d g_mode=%s\n", reps, B_boot, g_spec$name))
# dataset x scale cells are independent and seed themselves, so they run in parallel
cells <- expand.grid(sc = c("raw", "log1p"), ds = 1:3, stringsAsFactors = FALSE)
all_out <- parallel::mclapply(seq_len(nrow(cells)), function(i)
  run_dataset(candidate_specs()[[cells$ds[i]]], cells$sc[i]),
  mc.cores = min(nrow(cells), max(1L, parallel::detectCores() - 2L)), mc.preschedule = FALSE)
stopifnot(!any(vapply(all_out, inherits, logical(1), "try-error")))
results <- do.call(rbind, lapply(all_out, `[[`, "results"))
coefs   <- do.call(rbind, lapply(all_out, `[[`, "coefs"))
diags   <- do.call(rbind, lapply(all_out, `[[`, "diag"))
write_csv_stamped(results, "realdata_results.csv")
write_csv_stamped(coefs, "realdata_coefficients.csv")

# Diagnostics for the large-trace discussion (referee Q5): condition number,
# eigen-spectrum, residual platykurtosis g3 with bootstrap CI, and the share of splits in
# which the PMM2 fit was accepted (Newton converged to a maximum) per dataset x scale.
conv <- aggregate(accepted ~ dataset_id + scale, results, FUN = mean)
names(conv)[names(conv) == "accepted"] <- "pmm2_accept_rate"
diagnostics <- merge(diags, conv, by = c("dataset_id", "scale"), all.x = TRUE)
write_csv_stamped(diagnostics, "realdata_diagnostics.csv")

# Per dataset x scale x method: slope-variance trace + median RMSE -----------
coef_var   <- aggregate(estimate ~ dataset_id + scale + method + term, coefs,
                        FUN = function(z) var(z, na.rm = TRUE))
slope_trace <- aggregate(estimate ~ dataset_id + scale + method, coef_var,
                         FUN = function(z) sum(z, na.rm = TRUE))
names(slope_trace)[names(slope_trace) == "estimate"] <- "slope_var_trace"
metric <- aggregate(cbind(rmse_original, mae_original) ~ dataset_id + scale + method,
                    results, FUN = function(z) median(z, na.rm = TRUE))
ok_rate <- aggregate(ok ~ dataset_id + scale + method, results, FUN = mean)
summary_df <- Reduce(function(a, b) merge(a, b, all.x = TRUE),
  list(metric, slope_trace, ok_rate, diags[, c("dataset_id", "scale", "cond",
       "gamma3", "gamma4", "g2", "g3", "dispatch", "dispatch_status")]))
summary_df <- summary_df[order(summary_df$dataset_id, summary_df$scale, summary_df$method), ]
write_csv_stamped(summary_df, "realdata_method_summary.csv")

# Paired ratios vs OLS / RTE_CV on rmse_original -----------------------------
ratio_rows <- list(); k <- 0L
for (ds in unique(results$dataset_id)) for (sc in unique(results$scale)) {
  sub <- results[results$dataset_id == ds & results$scale == sc, ]
  w <- reshape(sub[, c("rep", "method", "rmse_original")], idvar = "rep",
               timevar = "method", direction = "wide")
  names(w) <- sub("rmse_original\\.", "", names(w))
  for (m in setdiff(unique(sub$method), "OLS")) {
    if (!all(c(m, "OLS", "RTE_CV") %in% names(w))) next
    k <- k + 1L
    ratio_rows[[k]] <- data.frame(dataset_id = ds, scale = sc, method = m,
      ratio_to_ols = median(w[[m]] / w[["OLS"]], na.rm = TRUE),
      ratio_to_rtecv = median(w[[m]] / w[["RTE_CV"]], na.rm = TRUE),
      stringsAsFactors = FALSE)
  }
}
write_csv_stamped(do.call(rbind, ratio_rows), "realdata_ratio_summary.csv")

# --- Worked example: full-sample estimates and bootstrap SEs (Remifentanil, raw) --
local({
  spec <- candidate_specs()[[2]]; mf <- make_model_frame(spec, "raw")
  sp <- standardize_split(mf, mf, spec$formula); x <- sp$x_train; y <- sp$y_train
  set.seed(seed); n <- nrow(x); inn <- sample.int(n, floor(CFG$inner_frac * n))
  B <- 500L; out <- list()
  mk <- function(m, e, V, k = NA, g = NA, sh = c(NA, NA)) data.frame(
    dataset_id = spec$id, n = n, method = m, term = sp$terms, estimate = e[-1],
    se = apply(V, 2, sd)[-1], k = k, g = g, s_min = sh[1], s_max = sh[2],
    stringsAsFactors = FALSE)
  for (b in c("OLS", "PMM2")) {
    Bin <- boot_base_coefs(b, x[inn, ], y[inn], B)
    est <- as.numeric(fit_base(b, x, y)); Bc <- boot_base_coefs(b, x, y, B, seed = seed)
    rows <- list(mk(b, est, Bc))
    for (tn in c("_RTE_CV", "_RTE_Stable")) {
      tune <- tune_method(method_spec(paste0(b, tn)), x[inn, ], y[inn], x[-inn, ], y[-inn],
                          g_spec, B, CFG$delta_main, boot_coefs = Bin)
      L <- rte_operator(x, tune$k, tune$g)
      rows[[tn]] <- mk(sub("^OLS_", "", paste0(b, tn)), as.numeric(L %*% est), Bc %*% t(L),
                       tune$k, tune$g, range(eigen_shrinkage(x, tune$k, tune$g)$s))
    }
    out[[b]] <- do.call(rbind, rows)
  }
  write_csv_stamped(do.call(rbind, out), "realdata_param_estimates.csv")
})

# --- Block D: Portland/Hald (MASS::cement, n=13) — ILLUSTRATIVE only ---------
portland <- local({
  cem <- load_local("MASS_cement_Hald_Portland.csv")
  names(cem) <- make.names(names(cem))
  ycol <- grep("^y$|^Y$|heat", names(cem), ignore.case = TRUE, value = TRUE)[1]
  xcol <- setdiff(names(cem), ycol)
  form <- as.formula(paste(ycol, "~", paste(xcol, collapse = " + ")))
  fit <- lm(form, cem); gf <- residual_g_factors(residuals(fit))
  Xc <- model.matrix(form, cem)
  cond <- kappa(scale(Xc[, colnames(Xc) != "(Intercept)", drop = FALSE]), exact = TRUE)
  Xs <- scale(Xc[, colnames(Xc) != "(Intercept)", drop = FALSE])
  ci <- boot_ci_slopes("OLS", Xs, cem[[ycol]], B = 1000, level = 0.95, seed = seed)
  loo <- t(vapply(seq_len(nrow(cem)), function(i)
    fit_ols_coef(Xs[-i, , drop = FALSE], cem[[ycol]][-i])[-1], numeric(ncol(Xs))))
  data.frame(dataset = "MASS::cement (Portland/Hald)", n = nrow(cem), cond = cond,
    gamma3 = gf$gamma3, gamma4 = gf$gamma4, g2 = gf$g2, g3 = gf$g3,
    var_reduction_pmm3 = 1 - gf$g3, mean_boot_ci_width = mean(ci$width),
    loo_slope_var_trace = sum(apply(loo, 2, var)), status = "illustrative",
    stringsAsFactors = FALSE)
})
write_csv_stamped(portland, "portland_diag.csv")

# --- compact markdown report ------------------------------------------------
local({
  path <- file.path(CFG$paths$results, "realdata_report.md")
  con <- file(path, open = "wt"); on.exit(close(con))
  wl <- function(...) writeLines(sprintf(...), con)
  wl("# PMM-RTE real-data report (Block E supporting + Block D illustrative)")
  writeLines("", con)
  wl("Generated: %s | reps=%d B=%d g_mode=%s | v%s",
     format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), reps, B_boot, g_spec$name, CFG$est_version)
  writeLines("", con)
  for (ds in unique(summary_df$dataset_id)) {
    b <- summary_df[summary_df$dataset_id == ds, ]
    wl("## %s", b$dataset_id[1]); writeLines("", con)
    for (sc in unique(b$scale)) {
      bb <- b[b$scale == sc, ]; d <- bb[1, ]
      wl("### scale=%s  (cond=%.1f, gamma3=%.3f, gamma4=%.3f, g2=%.3f, g3=%.3f, dispatch=%s/%s)",
         sc, d$cond, d$gamma3, d$gamma4, d$g2, d$g3, d$dispatch, d$dispatch_status)
      writeLines("| method | median RMSE | slope-var trace | ok |", con)
      writeLines("|---|---:|---:|---:|", con)
      for (i in seq_len(nrow(bb)))
        writeLines(sprintf("| %s | %.5g | %.5g | %.2f |", bb$method[i],
          bb$rmse_original[i], bb$slope_var_trace[i], bb$ok[i]), con)
      writeLines("", con)
    }
  }
  wl("## Portland/Hald (illustrative, n=%d)", portland$n)
  wl("- cond=%.3g, g2=%.3f, g3=%.3f, potential PMM3 variance reduction 1-g3=%.3f",
     portland$cond, portland$g2, portland$g3, portland$var_reduction_pmm3)
  wl("- mean bootstrap CI width=%.3g, LOO slope-var trace=%.3g (illustrative, no PMM claim; n=13)",
     portland$mean_boot_ci_width, portland$loo_slope_var_trace)
  message("  wrote ", path)
})
cat("[03] done.\n")
