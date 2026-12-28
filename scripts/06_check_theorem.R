#!/usr/bin/env Rscript
# 06_check_theorem.R — numerical check of the PMM covariance theorem and of its transfer
# through the RTE operator. The design is FIXED within a cell (the theorem conditions on
# X); only the errors are redrawn. Emits results/theorem_check.csv.

suppressPackageStartupMessages(library(EstemPMM))
source("R/config.R"); invisible(load_project(verbose = FALSE)); ensure_dirs()

reps <- as.integer(Sys.getenv("THEOREM_REPS", "2000")); p <- 4L; rho <- 0.9
catalog <- dgp_catalog()
grid <- expand.grid(n = c(50L, 100L, 200L, 500L, 1000L, 2000L),
                    error = c("gamma2", "exponential", "uniform", "tn1.5"),
                    stringsAsFactors = FALSE)
tr_var <- function(a) sum(apply(a, 2, stats::var))

one <- function(i) {
  n <- grid$n[i]; err <- grid$error[i]
  S <- if (err %in% c("gamma2", "exponential")) 2L else 3L
  fit <- if (S == 2L) fit_pmm2_coef else fit_pmm3_coef
  omega <- catalog[catalog$family == err, if (S == 2L) "g2" else "g3"]
  bt <- make_beta(p); set.seed(scenario_seed(700L + i, 0L)); X <- generate_x(n, p, rho)
  L <- rte_operator(X, 0.1 * n, 0)       # non-trivial shrinkage at every n: k = n/10, g = 0
  bo <- matrix(NA_real_, reps, p + 1L); bp <- bo; acc <- rep(NA, reps)
  for (r in seq_len(reps)) {
    set.seed(scenario_seed(700L + i, r))
    y <- as.numeric(X %*% bt) + generate_error(n, err)
    bo[r, ] <- fit_ols_coef(X, y); f <- fit(X, y); bp[r, ] <- as.numeric(f)
    acc[r] <- isTRUE(attr(f, if (S == 2L) "pmm2_accepted" else "pmm3_converged"))
  }
  ro <- (bo %*% t(L))[, -1]; rp <- (bp %*% t(L))[, -1]; bo <- bo[, -1]; bp <- bp[, -1]
  ratio <- function(id) c(tr_var(bp[id, ]) / tr_var(bo[id, ]), tr_var(rp[id, ]) / tr_var(ro[id, ]))
  est <- ratio(seq_len(reps)); set.seed(1L)
  bs <- replicate(500, ratio(sample.int(reps, replace = TRUE)))
  q <- apply(bs, 1, stats::quantile, c(.025, .975))
  data.frame(S = S, error = err, n = n, p = p, rho = rho, omega = omega,
             ratio_base = est[1], base_lo = q[1, 1], base_hi = q[2, 1],
             ratio_rte = est[2], rte_lo = q[1, 2], rte_hi = q[2, 2],
             accept_rate = mean(acc), reps_check = reps)
}
res <- parallel::mclapply(seq_len(nrow(grid)), one, mc.preschedule = FALSE,
                          mc.cores = max(1L, parallel::detectCores() - 2L))
write_csv_stamped(do.call(rbind, res), "theorem_check.csv")
