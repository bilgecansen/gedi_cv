# =============================================================================
# List every tile excluded from the pooled analysis, with the reason.
#   lt_1000_obs     : tile has >= 2 CV blocks but < min_obs usable observations
#                     (dropped by the >= 1000-obs tile filter)
#   single_cv_block : all of the tile's observations fall in ONE CV block, so
#                     leave-one-block-out CV is impossible -- the tile never
#                     enters the analysis and produces no metrics at all
#
# Reconstructed from the source data (Tile_ID + CVfold_ID). Predictors and
# responses are complete on this data, so raw row count == usable observations.
# Run from the project root:  Rscript scripts/list_excluded_tiles.R
# =============================================================================
suppressPackageStartupMessages(library(data.table))
setDTthreads(0)

years   <- c("2019", "2020", "2021", "2022", "2024")
min_obs <- 1000

excl <- rbindlist(lapply(years, function(y) {
  d   <- fread(sprintf("data/Obs_withCVfolds_%s.csv", y),
               select = c("Tile_ID", "CVfold_ID"))
  byt <- d[, .(obs = .N, n_folds = uniqueN(CVfold_ID)), by = Tile_ID]
  byt[, yr := as.integer(y)]
  rbind(
    byt[n_folds <  2,                  .(yr, Tile_ID, obs, n_folds,
                                         reason = "single_cv_block")],
    byt[n_folds >= 2 & obs < min_obs,  .(yr, Tile_ID, obs, n_folds,
                                         reason = "lt_1000_obs")]
  )
}))
setorder(excl, yr, reason, Tile_ID)

print(excl)
cat("\nTotal excluded tile-years:", nrow(excl), "\n")
fwrite(excl, "results/tiles_excluded.csv")
cat("saved -> results/tiles_excluded.csv\n")
