# =============================================================================
# Recompute POOLED cross-validation metrics from the per-fold metrics (no RF
# re-run needed). dplyr version -- operates only on the small rf_metrics_*.csv.
#
# For each (year, tile, variable) the 5 out-of-fold blocks are pooled into one
# set of metrics -- pooled MSE, RMSE, bias, NRMSE and R2 -- reconstructed
# exactly from the stored per-fold sufficient stats (N, MSE, bias, mean_obs,
# mean_pred, R2). MSE/bias/means pool by size-weighting; R2 uses the within+
# between SS decomposition. These feed bias correction, inverse-MSE weighting of
# overlapping tiles, and NRMSE comparison of tile performance across variables.
#
# Tiles with fewer than min_obs total observations are EXCLUDED (>= 1000 tiles
# only), matching the analysis threshold.
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(ggplot2)
})

# Paths are relative to the PROJECT ROOT -- run from there: Rscript scripts/pool_r2.R
vars    <- c("rh98","num_detectedmodes","cover","fhd_normal","pai",
             "pavd_0_5","pavd_0_10","pavd_10_20","pavd_20_35")
years   <- c("2019","2020","2021","2022","2024")
min_obs <- 1000          # tiles with fewer TOTAL observations are excluded
dir.create("figures", showWarnings = FALSE)

# Pool a group's per-fold rows into all pooled metrics, reconstructed exactly
# from the stored per-fold sufficient stats (equals what you'd get from the raw
# pooled out-of-fold predictions). MSE/bias/means are size-weighted; R2 uses the
# within+between SS decomposition. Returns a 1-row data.frame so dplyr::summarise
# unpacks it into columns. bias = predicted - observed (positive = over-predict).
pool_stats <- function(N, MSE, bias, mean_obs, mean_pred, R2) {
  totalN <- sum(N)
  mo     <- sum(N * mean_obs)  / totalN          # grand mean observed
  mp     <- sum(N * mean_pred) / totalN          # grand mean predicted
  mse    <- sum(N * MSE)  / totalN               # pooled MSE
  rmse   <- sqrt(mse)
  bias_p <- sum(N * bias) / totalN               # pooled bias (pred - obs)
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

# ---- read + combine all years ---------------------------------------------
all <- bind_rows(lapply(years, function(y) {
  read_csv(sprintf("results/rf_metrics_%s.csv", y), show_col_types = FALSE) %>%
    mutate(yr = y)
}))

# ---- tile size and the >= min_obs filter ----------------------------------
tile_obs <- all %>%
  group_by(yr, Tile_ID, response) %>%
  summarise(tileN = sum(N), .groups = "drop") %>%   # obs per response
  group_by(yr, Tile_ID) %>%
  summarise(obs = max(tileN), .groups = "drop")     # tile size = biggest response

keep    <- tile_obs %>% filter(obs >= min_obs) %>% select(yr, Tile_ID)
dropped <- tile_obs %>% filter(obs <  min_obs)
cat(sprintf("Excluded %d tile-years with < %d obs (of %d total tiles)\n",
            nrow(dropped), min_obs, nrow(tile_obs)))

all <- all %>% semi_join(keep, by = c("yr", "Tile_ID"))   # keep tiles >= min_obs

# ---- per-tile pooled R2 (for the plots) -----------------------------------
tile_pool <- all %>%
  group_by(yr, Tile_ID, response) %>%
  summarise(pool_stats(N, MSE, bias, mean_obs, mean_pred, R2), .groups = "drop")

for (y in years) {
  aggp <- tile_pool %>%
    filter(yr == y, !is.na(pooled_R2)) %>%
    mutate(response = factor(response, levels = vars),
           Tile_ID  = factor(Tile_ID, levels = sort(unique(Tile_ID))))
  p <- ggplot(aggp, aes(Tile_ID, pooled_R2)) +
    geom_col(fill = "darkorange") +
    facet_wrap(~ response, ncol = 3, scales = "free_y") +
    labs(title = paste("Pooled CV R² per tile (all 5 blocks combined) -", y),
         subtitle = paste0("single R² from pooled out-of-fold predictions; tiles with >= ",
                           min_obs, " obs only"),
         x = "Tile_ID", y = expression(R^2)) +
    theme_bw(base_size = 9) +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, size = 4))
  ggsave(sprintf("figures/rf_r2_barplot_pooled_%s.png", y), p, width = 14, height = 9, dpi = 150)
  cat("plot ->", sprintf("figures/rf_r2_barplot_pooled_%s.png", y), "\n")
}

# ---- (A) median across tiles of the per-tile pooled R2 --------------------
med_tile <- tile_pool %>%
  group_by(yr, response) %>%
  summarise(v = median(pooled_R2, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = yr, values_from = v) %>%
  arrange(match(response, vars))

# ---- (B) single globally-pooled R2 per variable-year ----------------------
glob_w <- all %>%
  group_by(yr, response) %>%
  summarise(pool_stats(N, MSE, bias, mean_obs, mean_pred, R2), .groups = "drop") %>%
  select(yr, response, pooled_R2) %>%
  pivot_wider(names_from = yr, values_from = pooled_R2) %>%
  arrange(match(response, vars))

# ---- (C) single pooled R2 per variable, ALL YEARS combined ----------------
overall <- all %>%
  group_by(response) %>%
  summarise(pool_stats(N, MSE, bias, mean_obs, mean_pred, R2), .groups = "drop") %>%
  mutate(pooled_R2 = round(pooled_R2, 3)) %>%
  arrange(match(response, vars))

# ---- combined table: pooled R2 per variable, each year + overall ----------
yrcols <- sort(years)                         # chronological 2019..2024
summary_tbl <- glob_w %>%
  left_join(select(overall, response, overall = pooled_R2), by = "response") %>%
  mutate(across(all_of(yrcols), ~ round(.x, 3))) %>%
  select(response, all_of(yrcols), overall) %>%
  arrange(match(response, vars))

cat("\n=== (A) Median of per-tile POOLED R2, by variable x year (>= min_obs tiles) ===\n")
print(as.data.frame(med_tile), digits = 2)
cat("\n=== (B) Single GLOBALLY-POOLED R2 (all kept tiles+folds), by variable x year ===\n")
print(as.data.frame(glob_w), digits = 2)
cat("\n=== (C) Single pooled R2 per variable, ALL YEARS combined (>= min_obs tiles) ===\n")
print(as.data.frame(overall))
cat("\n=== Pooled R2 per variable: annual + overall ===\n")
print(as.data.frame(summary_tbl))

cat("\n=== per-tile pooled metrics (head) ===\n")
print(head(as.data.frame(tile_pool)), digits = 4)

write_csv(tile_pool,   "results/rf_pooled_metrics_by_tile.csv")
write_csv(overall,     "results/rf_pooled_r2_allyears.csv")
write_csv(summary_tbl, "results/rf_pooled_r2_summary.csv")
cat("\nper-tile pooled metrics -> results/rf_pooled_metrics_by_tile.csv\n")
cat("all-years pooled R2     -> results/rf_pooled_r2_allyears.csv\n")
cat("annual + overall        -> results/rf_pooled_r2_summary.csv\n")
