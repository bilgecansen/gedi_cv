# =============================================================================
# Per-tile Random Forest with spatial (leave-one-block-out) cross-validation
# across multiple years, with full prediction-accuracy metrics.
#
# For every (year, tile, response variable, CV block) we:
#   - leave one spatial block (CVfold_ID) out,
#   - train a RF on the other 4 blocks,
#   - predict the left-out block,
#   - compute a suite of accuracy metrics.
#
# Parallelisation: one YEAR loaded at a time; tiles processed in parallel with
# a FORK-based backend (registerDoParallel(cores=...) -> mclapply on macOS/Linux).
# Forked workers share the loaded year table copy-on-write, so the large table
# is NOT duplicated per worker -- each worker only materialises its own tile.
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)   # fread + slicing the multi-GB source files (memory path)
  library(ranger)
  library(foreach)
  library(doParallel)
  library(ggplot2)
  library(dplyr)        # small per-tile summary in the plotting step
})

# ---------------------------------------------------------------------------
# 1. Settings
# ---------------------------------------------------------------------------
# Optional test overrides (env vars):
#   RF_YEARS="2022"      restrict to these years
#   RF_MAX_TILES="2"     only the N biggest tiles (0 = all)
#   RF_TILES="1,2"       only these specific Tile_IDs (overrides RF_MAX_TILES)
years_env   <- Sys.getenv("RF_YEARS", "2019,2020,2021,2022,2024")
years       <- strsplit(years_env, ",")[[1]]
max_tiles   <- suppressWarnings(as.integer(Sys.getenv("RF_MAX_TILES", "0")))  # 0 = all
tiles_env   <- Sys.getenv("RF_TILES", "")
only_tiles  <- if (nzchar(tiles_env)) as.numeric(strsplit(tiles_env, ",")[[1]]) else NULL

# Paths are relative to the PROJECT ROOT -- run this script from there, e.g.
#   Rscript scripts/rf_tiles_cv.R
file_tmpl   <- "data/Obs_withCVfolds_%s.csv"     # %s -> year
metrics_csv <- "results/rf_metrics_%s.csv"       # per-year metrics (ALL folds)
plot_png    <- "figures/rf_r2_barplot_%s.png"    # per-year faceted barplot
for (d in c("results", "figures")) dir.create(d, showWarnings = FALSE)

# Tiles with fewer than this many usable observations (complete-predictor rows)
# are excluded from the analysis entirely: no RF is fit, no rows written to the
# metrics CSV, and they are not plotted.
min_tile_obs <- 1000

response_vars <- c("rh98", "num_detectedmodes", "cover", "fhd_normal", "pai",
                   "pavd_0_5", "pavd_0_10", "pavd_10_20", "pavd_20_35")

predictors <- sprintf("A%02d", 0:63)             # A00 .. A63
tile_col   <- "Tile_ID"
fold_col   <- "CVfold_ID"
year_col   <- "Year"

# --- Random forest hyperparameters -----------------------------------------
n_trees       <- 100    # num.trees
mtry          <- 8      # mtry
min_node_size <- 5      # min.node.size
sample_frac   <- 0.6    # sample.fraction (observation fraction for bagging)
max_nodes     <- NULL   # NULL = unlimited (ranger has no maxnodes; see below)
replace       <- TRUE   # TRUE = bootstrap bagging
rf_seed       <- 42
ranger_max_depth <- if (is.null(max_nodes)) 0L else NULL  # 0 = unlimited depth

# ---------------------------------------------------------------------------
# 2. Metric helper: all requested metrics for one obs/pred vector pair
# ---------------------------------------------------------------------------
compute_metrics <- function(obs, pred) {
  n        <- length(obs)
  mean_obs <- mean(obs)
  resid    <- pred - obs
  mse      <- mean(resid^2)
  rmse     <- sqrt(mse)
  ss_tot   <- sum((obs - mean_obs)^2)
  data.frame(
    mean_obs  = mean_obs,
    mean_pred = mean(pred),
    bias      = mean(resid),
    MAE       = mean(abs(resid)),
    MSE       = mse,
    RMSE      = rmse,
    NRMSE     = if (mean_obs != 0) rmse / mean_obs else NA_real_,
    R2        = if (ss_tot > 0) 1 - sum(resid^2) / ss_tot else NA_real_,
    N         = n
  )
}

# Pool a group's per-fold rows into all pooled metrics (same reconstruction as
# scripts/pool_r2.R). MSE/bias/means pool by size-weighting; R2 uses the within+
# between SS decomposition. bias = predicted - observed. Returns a 1-row
# data.frame so dplyr::summarise() unpacks it into columns (the plot uses R2).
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

# ---------------------------------------------------------------------------
# 3. Worker: all metrics for one tile (9 response vars x 5 CV blocks)
# ---------------------------------------------------------------------------
process_tile <- function(dtile, yr, tile) {
  setDTthreads(1L)                                   # no nested threading
  dtile <- as.data.frame(dtile)

  # Rows with complete predictors (shared across all response variables)
  ok_pred <- stats::complete.cases(dtile[, predictors])
  dtile   <- dtile[ok_pred, ]

  # Exclude undersized tiles from the analysis entirely
  if (nrow(dtile) < min_tile_obs) return(NULL)

  folds <- sort(unique(dtile[[fold_col]]))
  rows  <- list()

  for (resp in response_vars) {
    d <- dtile[!is.na(dtile[[resp]]), c(predictors, resp, fold_col)]

    for (f in folds) {
      test_idx  <- d[[fold_col]] == f
      train <- d[!test_idx, ]
      test  <- d[ test_idx, ]
      if (nrow(train) == 0 || nrow(test) == 0) next

      m <- tryCatch({
        model <- ranger(
          x = train[, predictors], y = train[[resp]],
          num.trees = n_trees, mtry = mtry, min.node.size = min_node_size,
          sample.fraction = sample_frac, replace = replace,
          max.depth = ranger_max_depth, num.threads = 1L, seed = rf_seed,
          verbose = FALSE
        )
        pred <- predict(model, data = test[, predictors])$predictions
        compute_metrics(test[[resp]], pred)
      }, error = function(e) NULL)
      if (is.null(m)) next

      rows[[length(rows) + 1L]] <- cbind(
        data.frame(Year = yr, Tile_ID = tile, response = resp, CVfold_ID = f),
        m
      )
    }
  }
  if (length(rows)) do.call(rbind, rows) else NULL
}

# ---------------------------------------------------------------------------
# 4. Parallel backend (fork-based -> shared memory)
# ---------------------------------------------------------------------------
# Worker count is capped by RF_WORKERS (default = all cores). Lower it to reduce
# peak memory: each concurrent worker holds ~0.5-1.5 GB of private working set
# (tile copies + ranger model), so memory scales roughly linearly with workers.
n_workers <- suppressWarnings(as.integer(Sys.getenv("RF_WORKERS", "")))
if (is.na(n_workers) || n_workers < 1) n_workers <- parallel::detectCores()
registerDoParallel(cores = n_workers)   # multicore/fork backend on macOS/Linux
cat("Fork workers:", n_workers, "\n")

keep_cols <- c(predictors, response_vars, tile_col, fold_col, year_col)

# ---------------------------------------------------------------------------
# 5. Loop over years
# ---------------------------------------------------------------------------
for (yr in years) {
  infile <- sprintf(file_tmpl, yr)
  if (!file.exists(infile)) { cat("SKIP (missing):", infile, "\n"); next }

  cat("\n==== Year", yr, "====\n")
  t_read <- Sys.time()
  setDTthreads(0L)                                   # use all threads for fread
  dat <- fread(infile, select = keep_cols, showProgress = FALSE)
  cat(sprintf("  read %s: %d rows in %.0fs\n", infile, nrow(dat),
              as.numeric(difftime(Sys.time(), t_read, units = "secs"))))
  setDTthreads(1L)                                   # quiet threads before forking

  # Order tiles biggest-first so the heaviest work starts earliest -> better
  # load balancing across workers (dynamic scheduling via preschedule=FALSE).
  tile_sizes <- sort(table(dat[[tile_col]]), decreasing = TRUE)
  tiles <- as.numeric(names(tile_sizes))
  if (!is.null(only_tiles))              tiles <- tiles[tiles %in% only_tiles]
  else if (!is.na(max_tiles) && max_tiles > 0) tiles <- head(tiles, max_tiles)
  cat("  tiles:", length(tiles), "\n")

  t_fit <- Sys.time()
  # Parallel across tiles. Each fork slices its tile from the shared `dat`
  # (copy-on-write) and computes all 9 vars x 5 blocks. preschedule=FALSE gives
  # dynamic load balancing (one fork per tile, up to n_workers at a time).
  results <- foreach(tl = tiles, .combine = rbind, .inorder = FALSE,
                     .errorhandling = "remove",
                     .options.multicore = list(preschedule = FALSE)) %dopar% {
    dtile <- dat[dat[[tile_col]] == tl, ]            # COW slice, small
    process_tile(dtile, as.integer(yr), tl)
  }
  cat(sprintf("  fitted %d tiles in %.0fs\n", length(tiles),
              as.numeric(difftime(Sys.time(), t_fit, units = "secs"))))

  # ---- save per-year metrics -------------------------------------------
  out_csv <- sprintf(metrics_csv, yr)
  fwrite(results, out_csv)
  cat("  metrics ->", out_csv, "(", nrow(results), "rows )\n")

  # ---- per-year faceted barplot: POOLED R2 per tile (5 blocks combined) --
  # `results` is small (~ tiles x 9 vars x 5 folds), so dplyr is used here for
  # readability. summarise() unpacks pool_stats()'s 1-row data.frame into the
  # pooled_R2 and totalN columns, one row per (Tile_ID, response) group.
  agg <- results %>%
    group_by(Tile_ID, response) %>%
    summarise(pool_stats(N, MSE, bias, mean_obs, mean_pred, R2), .groups = "drop") %>%
    filter(!is.na(pooled_R2)) %>%    # all tiles here already have >= min_tile_obs
    mutate(response = factor(response, levels = response_vars),
           Tile_ID  = factor(Tile_ID, levels = sort(unique(Tile_ID))))

  p <- ggplot(agg, aes(x = Tile_ID, y = pooled_R2)) +
    geom_col(fill = "steelblue") +
    facet_wrap(~ response, ncol = 3, scales = "free_y") +
    labs(title = paste("Pooled CV R² per tile (5 blocks combined) -", yr),
         subtitle = paste0("single R² from pooled out-of-fold predictions; tiles with >= ",
                           min_tile_obs, " obs only"),
         x = "Tile_ID", y = expression(R^2)) +
    theme_bw(base_size = 9) +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, size = 4))

  out_png <- sprintf(plot_png, yr)
  ggsave(out_png, p, width = 14, height = 9, dpi = 150)
  cat("  plot    ->", out_png, "\n")

  rm(dat, results, agg); gc(FALSE)
}

cat("\nDone.\n")
