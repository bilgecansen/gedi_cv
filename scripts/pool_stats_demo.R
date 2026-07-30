# Demonstration: pool_stats (from per-fold summary stats) reproduces every
# pooled metric -- MSE, RMSE, bias, NRMSE, R2 -- computed directly from the raw
# observations & predictions.

# ---- the function under test (identical to the one in pool_r2.R) ----------
pool_stats <- function(N, MSE, bias, mean_obs, mean_pred, R2) {
  totalN <- sum(N)
  mo     <- sum(N * mean_obs)  / totalN
  mp     <- sum(N * mean_pred) / totalN
  mse    <- sum(N * MSE)  / totalN
  rmse   <- sqrt(mse)
  bias_p <- sum(N * bias) / totalN
  ss_res_f <- N * MSE
  ss_tot_f <- ifelse(is.na(R2), 0, ss_res_f / (1 - R2))
  ss_tot_f[!is.finite(ss_tot_f)] <- 0            # guard R2 == 1 (perfect fold)
  SStot    <- sum(ss_tot_f + N * (mean_obs - mo)^2)
  data.frame(N            = totalN,
             mean_obs     = mo,
             mean_pred    = mp,
             pooled_bias  = bias_p,
             pooled_MSE   = mse,
             pooled_RMSE  = rmse,
             pooled_NRMSE = if (mo != 0) rmse / mo else NA_real_,
             pooled_R2    = if (SStot > 0) 1 - sum(ss_res_f) / SStot else NA_real_)
}

# ---- mock data: 5 folds, different sizes & means; fold 3 is constant -------
set.seed(1)
gen <- function(f, n, m) {                       # normal fold
  obs <- rnorm(n, mean = m, sd = 2)
  data.frame(fold = f, observed = obs,
             predicted = obs + rnorm(n, mean = 0.3, sd = 1.5))  # biased + noisy
}
const_fold <- function(f, n, val) {              # constant observations -> R2 = NA
  data.frame(fold = f, observed = rep(val, n),
             predicted = val + rnorm(n, mean = 0.3, sd = 1.5))
}
d <- rbind(gen(1, 40, 2), gen(2, 60, 5), const_fold(3, 30, 8),
           gen(4, 50, 3), gen(5, 20, 6))

# ---- per-fold summary stats (what our pipeline stores) --------------------
per_fold <- do.call(rbind, lapply(sort(unique(d$fold)), function(f) {
  s <- d[d$fold == f, ]; o <- s$observed; p <- s$predicted
  ss_tot <- sum((o - mean(o))^2)
  data.frame(fold = f, N = length(o), MSE = mean((p - o)^2), bias = mean(p - o),
             mean_obs = mean(o), mean_pred = mean(p),
             R2 = if (ss_tot > 0) 1 - sum((o - p)^2) / ss_tot else NA_real_)
}))
cat("Per-fold summary stats (the inputs to pool_stats):\n")
print(per_fold, digits = 4, row.names = FALSE)

# ---- (1) reconstruct from summary stats -----------------------------------
recon <- pool_stats(per_fold$N, per_fold$MSE, per_fold$bias,
                    per_fold$mean_obs, per_fold$mean_pred, per_fold$R2)

# ---- (2) compute the same metrics directly from all raw obs/pred ----------
o <- d$observed; p <- d$predicted; mse <- mean((p - o)^2)
direct <- data.frame(N = length(o), mean_obs = mean(o), mean_pred = mean(p),
                     pooled_bias = mean(p - o), pooled_MSE = mse,
                     pooled_RMSE = sqrt(mse), pooled_NRMSE = sqrt(mse) / mean(o),
                     pooled_R2 = 1 - sum((o - p)^2) / sum((o - mean(o))^2))

# ---- compare --------------------------------------------------------------
cmp <- data.frame(
  metric        = names(direct),
  reconstructed = unlist(recon[names(direct)]),
  direct        = unlist(direct),
  match = mapply(function(a, b) isTRUE(all.equal(a, b)),
                 recon[names(direct)], direct),
  row.names = NULL)
cat("\nReconstructed (pool_stats) vs direct (raw obs/pred):\n")
print(cmp, digits = 8, row.names = FALSE)
cat("\nAll metrics identical? ", all(cmp$match), "\n")
