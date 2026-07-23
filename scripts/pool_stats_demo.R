# Demonstration: pool_stats (from per-fold summary stats) == pooled R2 computed
# directly from the raw observations & predictions.

# ---- the function under test (identical to the one in pool_r2.R) ----------
pool_stats <- function(N, MSE, mean_obs, R2) {
  ss_res_f <- N * MSE
  ss_tot_f <- ifelse(is.na(R2), 0, ss_res_f / (1 - R2))
  ss_tot_f[!is.finite(ss_tot_f)] <- 0            # guard R2 == 1 (perfect fold)
  gm    <- sum(N * mean_obs) / sum(N)
  SSres <- sum(ss_res_f)
  SStot <- sum(ss_tot_f + N * (mean_obs - gm)^2)
  data.frame(pooled_R2 = if (SStot > 0) 1 - SSres / SStot else NA_real_,
             totalN    = sum(N))
}

# ---- mock data: 5 folds, different sizes & means; fold 3 is constant -------
set.seed(1)
gen <- function(f, n, m) {                       # normal fold
  obs  <- rnorm(n, mean = m, sd = 2)
  data.frame(fold = f, observed = obs,
             predicted = obs + rnorm(n, mean = 0.3, sd = 1.5))  # biased + noisy
}
const_fold <- function(f, n, val) {              # constant observations -> R2 = NA
  data.frame(fold = f, observed = rep(val, n),
             predicted = val + rnorm(n, mean = 0.3, sd = 1.5))
}
d <- rbind(gen(1, 40, 2), gen(2, 60, 5), const_fold(3, 30, 8),
           gen(4, 50, 3), gen(5, 20, 6))

# ---- build the per-fold summary stats (what our pipeline stores) ----------
per_fold <- do.call(rbind, lapply(sort(unique(d$fold)), function(f) {
  s <- d[d$fold == f, ]; o <- s$observed; p <- s$predicted
  ss_tot <- sum((o - mean(o))^2)
  data.frame(fold = f, N = length(o), MSE = mean((p - o)^2), mean_obs = mean(o),
             R2 = if (ss_tot > 0) 1 - sum((o - p)^2) / ss_tot else NA_real_)
}))
cat("Per-fold summary stats (the inputs to pool_stats):\n")
print(per_fold, digits = 4, row.names = FALSE)

# ---- (1) reconstruct from summary stats -----------------------------------
recon <- pool_stats(per_fold$N, per_fold$MSE, per_fold$mean_obs, per_fold$R2)

# ---- (2) compute pooled R2 directly from all raw obs/pred -----------------
o <- d$observed; p <- d$predicted
direct <- data.frame(pooled_R2 = 1 - sum((o - p)^2) / sum((o - mean(o))^2),
                     totalN    = length(o))

cat("\nReconstructed (pool_stats):", sprintf("R2=%.10f  N=%d", recon$pooled_R2,  recon$totalN),  "\n")
cat("Direct (raw obs/pred):     ", sprintf("R2=%.10f  N=%d", direct$pooled_R2, direct$totalN), "\n")
cat("\nIdentical R2? ", isTRUE(all.equal(recon$pooled_R2, direct$pooled_R2)),
    "  | Identical N? ", recon$totalN == direct$totalN, "\n")
