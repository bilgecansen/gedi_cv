# =============================================================================
# Record per-point out-of-fold predictions (for post-hoc spatial filtering).
#
# Re-fits the SAME leave-one-block-out CV as scripts/rf_tiles_cv.R -- identical
# hyperparameters + seed, same >= min_tile_obs tile filter -- but instead of
# aggregating to metrics, it saves every point's observed & predicted value for
# all 9 variables together with its coordinates. The existing pipeline and its
# outputs are NOT touched. Because the seed and data are identical, these
# predictions correspond exactly to the models behind rf_metrics_*.csv.
#
# Output: results/predictions_<year>.rds  (one row per GEDI point)
# Run from the project root. Env overrides for testing:
#   RF_YEARS, RF_TILES, RF_MAX_TILES, RF_WORKERS
# =============================================================================
suppressPackageStartupMessages({
  library(data.table); library(ranger); library(foreach); library(doParallel)
})

years_env  <- Sys.getenv("RF_YEARS", "2019,2020,2021,2022,2024")
years      <- strsplit(years_env, ",")[[1]]
max_tiles  <- suppressWarnings(as.integer(Sys.getenv("RF_MAX_TILES", "0")))
tiles_env  <- Sys.getenv("RF_TILES", "")
only_tiles <- if (nzchar(tiles_env)) as.numeric(strsplit(tiles_env, ",")[[1]]) else NULL

data_tmpl <- "data/Obs_withCVfolds_%s.csv"
out_tmpl  <- "results/predictions_%s.rds"
dir.create("results", showWarnings = FALSE)

response_vars <- c("rh98","num_detectedmodes","cover","fhd_normal","pai",
                   "pavd_0_5","pavd_0_10","pavd_10_20","pavd_20_35")
predictors <- sprintf("A%02d", 0:63)
tile_col <- "Tile_ID"; fold_col <- "CVfold_ID"; year_col <- "Year"
id_cols  <- c("Obs_ID", "Longitude", "Latitude")

# --- hyperparameters: identical to rf_tiles_cv.R (same models) --------------
n_trees <- 100; mtry <- 8; min_node_size <- 5; sample_frac <- 0.6
replace <- TRUE; max_nodes <- NULL; rf_seed <- 42; min_tile_obs <- 1000
ranger_max_depth <- if (is.null(max_nodes)) 0L else NULL

# --- worker: per-point OOF predictions for one tile (9 vars x folds) --------
record_tile <- function(dtile, yr, tile) {
  setDTthreads(1L)
  dtile <- as.data.frame(dtile)
  dtile <- dtile[stats::complete.cases(dtile[, predictors]), ]
  if (nrow(dtile) < min_tile_obs) return(NULL)
  folds <- sort(unique(dtile[[fold_col]]))

  out <- data.frame(Year = yr, Tile_ID = tile,
                    CVfold_ID = dtile[[fold_col]],
                    Obs_ID    = dtile[["Obs_ID"]],
                    Longitude = dtile[["Longitude"]],
                    Latitude  = dtile[["Latitude"]])

  for (resp in response_vars) {
    y    <- dtile[[resp]]
    keep <- !is.na(y)                          # matches main pipeline (drop NA resp)
    oof  <- rep(NA_real_, nrow(dtile))
    for (f in folds) {
      test_idx <- keep & dtile[[fold_col]] == f
      tr_idx   <- keep & dtile[[fold_col]] != f
      if (!any(tr_idx) || !any(test_idx)) next
      m <- tryCatch(
        ranger(x = dtile[tr_idx, predictors], y = y[tr_idx],
               num.trees = n_trees, mtry = mtry, min.node.size = min_node_size,
               sample.fraction = sample_frac, replace = replace,
               max.depth = ranger_max_depth, num.threads = 1L,
               seed = rf_seed, verbose = FALSE),
        error = function(e) NULL)
      if (is.null(m)) next
      oof[test_idx] <- predict(m, data = dtile[test_idx, predictors])$predictions
    }
    out[[paste0("obs_",  resp)]] <- y
    out[[paste0("pred_", resp)]] <- oof
  }
  out
}

# --- parallel backend (fork; leave cores free via RF_WORKERS) ---------------
n_workers <- suppressWarnings(as.integer(Sys.getenv("RF_WORKERS", "")))
if (is.na(n_workers) || n_workers < 1) n_workers <- parallel::detectCores()
registerDoParallel(cores = n_workers)
cat("Fork workers:", n_workers, "\n")

keep_cols <- c(predictors, response_vars, tile_col, fold_col, year_col, id_cols)

for (yr in years) {
  infile <- sprintf(data_tmpl, yr)
  if (!file.exists(infile)) { cat("SKIP (missing):", infile, "\n"); next }

  cat("\n==== Year", yr, "====\n")
  t0 <- Sys.time(); setDTthreads(0L)
  dat <- fread(infile, select = keep_cols, showProgress = FALSE)
  cat(sprintf("  read %d rows in %.0fs\n", nrow(dat),
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  setDTthreads(1L)

  tile_sizes <- sort(table(dat[[tile_col]]), decreasing = TRUE)
  tiles <- as.numeric(names(tile_sizes))
  if (!is.null(only_tiles))                    tiles <- tiles[tiles %in% only_tiles]
  else if (!is.na(max_tiles) && max_tiles > 0) tiles <- head(tiles, max_tiles)
  cat("  tiles:", length(tiles), "\n")

  t1 <- Sys.time()
  preds <- foreach(tl = tiles, .combine = rbind, .inorder = FALSE,
                   .errorhandling = "remove",
                   .options.multicore = list(preschedule = FALSE)) %dopar% {
    record_tile(dat[dat[[tile_col]] == tl, ], as.integer(yr), tl)
  }
  cat(sprintf("  fitted %d tiles in %.0fs\n", length(tiles),
              as.numeric(difftime(Sys.time(), t1, units = "secs"))))

  outfile <- sprintf(out_tmpl, yr)
  saveRDS(preds, outfile)
  cat("  predictions ->", outfile, "(", nrow(preds), "rows )\n")
  rm(dat, preds); gc(FALSE)
}
cat("\nDone.\n")
