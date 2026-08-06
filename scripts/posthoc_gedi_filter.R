# =============================================================================
# Post-hoc pooled CV metrics using ONLY points that fall on non-NA cells of the
# landscape-category raster data/gedi_filter.tif (categories 1/2/3 combined,
# NA cells dropped). No model re-fitting -- uses the saved per-point out-of-fold
# predictions from scripts/record_predictions.R.
#
# Points are reprojected from WGS84 (Longitude/Latitude) to the raster CRS
# (EPSG:6610) before extraction. Reports pooled R2, MSE, RMSE, bias, NRMSE per
# variable, per year and overall (all years' retained points pooled).
# Run from the project root.
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(terra) })

years     <- c("2019","2020","2021","2022","2024")
resp      <- c("rh98","num_detectedmodes","cover","fhd_normal","pai",
               "pavd_0_5","pavd_0_10","pavd_10_20","pavd_20_35")
pred_tmpl <- "results/predictions_%s.rds"
raster_f  <- "data/gedi_filter.tif"
keep_vals <- c(1, 2, 3)                        # categories to keep (combined)

r        <- rast(raster_f)
val_cols <- c(paste0("obs_", resp), paste0("pred_", resp))

# Load each year, tag each point with its raster category, keep non-NA cells.
slim <- rbindlist(lapply(years, function(y) {
  f <- sprintf(pred_tmpl, y)
  if (!file.exists(f)) { cat("skip (missing):", f, "\n"); return(NULL) }
  d  <- as.data.table(readRDS(f))
  vp <- project(vect(as.data.frame(d[, .(Longitude, Latitude)]),
                     geom = c("Longitude", "Latitude"), crs = "EPSG:4326"),
                crs(r))
  d[, cat := terra::extract(r, vp)[, 2]]
  d  <- d[cat %in% keep_vals]
  d[, yr := as.integer(y)]
  cat(sprintf("  %s: %d points on non-NA cells\n", y, nrow(d)))
  d[, c("yr", val_cols), with = FALSE]
}))
cat("\nTotal points on non-NA cells:", nrow(slim), "\n")

# pooled metrics for one obs/pred pair
pm <- function(o, p) {
  ok <- is.finite(o) & is.finite(p); o <- o[ok]; p <- p[ok]; e <- p - o
  mse <- mean(e^2)
  data.frame(N = length(o), R2 = 1 - sum(e^2) / sum((o - mean(o))^2),
             MSE = mse, RMSE = sqrt(mse), bias = mean(e), NRMSE = sqrt(mse) / mean(o))
}
metrics_for <- function(dt, label)
  rbindlist(lapply(resp, function(rr)
    data.table(scope = label, response = rr,
               pm(dt[[paste0("obs_", rr)]], dt[[paste0("pred_", rr)]]))))

res <- rbindlist(c(lapply(years, function(y) metrics_for(slim[yr == as.integer(y)], y)),
                   list(metrics_for(slim, "overall"))))
res[, response := factor(response, levels = resp)]
setorder(res, scope, response)

# R2 wide table (variable x year + overall), like the earlier summary
r2w <- dcast(res, response ~ scope, value.var = "R2")
setcolorder(r2w, c("response", years, "overall"))

cat("\n=== Pooled R2 on non-NA-cell points: annual + overall ===\n")
print(as.data.frame(r2w), digits = 3)

fwrite(res, "results/gedi_filtered_metrics.csv")
fwrite(r2w, "results/gedi_filtered_r2_summary.csv")
cat("\nfull metrics (all vars) -> results/gedi_filtered_metrics.csv\n")
cat("R2 summary              -> results/gedi_filtered_r2_summary.csv\n")
