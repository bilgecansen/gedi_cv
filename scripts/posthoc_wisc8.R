# =============================================================================
# Post-hoc pooled R2 by landcover class (data/wisc8.tif, 8 categories).
# For EACH class, keep only the points that fall on that class's cells and
# compute pooled CV R2 per variable, per year and overall. No model re-fitting;
# uses the saved per-point OOF predictions. Same table structure as the
# gedi_filter analysis (filtered vs unfiltered R2).
# Run from the project root.
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(terra) })
setDTthreads(0)

years    <- c("2019","2020","2021","2022","2024")
resp     <- c("rh98","num_detectedmodes","cover","fhd_normal","pai",
              "pavd_0_5","pavd_0_10","pavd_10_20","pavd_20_35")
raster_f <- "data/wisc8.tif"

r    <- rast(raster_f)
cats <- levels(r)[[1]][[2]]                    # 8 class labels, in value order 1..8
val_cols <- c(paste0("obs_", resp), paste0("pred_", resp))

# --- load each year, tag each point with its landcover class ---------------
slim <- rbindlist(lapply(years, function(y) {
  d  <- as.data.table(readRDS(sprintf("results/predictions_%s.rds", y)))
  vp <- project(vect(as.data.frame(d[, .(Longitude, Latitude)]),
                     geom = c("Longitude", "Latitude"), crs = "EPSG:4326"), crs(r))
  d[, lc := as.character(terra::extract(r, vp)[[2]])]
  d  <- d[!is.na(lc)]
  d[, yr := as.integer(y)]
  cat(sprintf("  %s: %d points classified\n", y, nrow(d)))
  d[, c("yr", "lc", val_cols), with = FALSE]
}))
cat("Total classified points:", nrow(slim), "\n")

r2_of <- function(o, p) {
  ok <- is.finite(o) & is.finite(p); o <- o[ok]; p <- p[ok]
  if (length(o) < 2) return(NA_real_)
  sst <- sum((o - mean(o))^2); if (sst == 0) return(NA_real_)
  1 - sum((p - o)^2) / sst
}

uf <- melt(fread("results/rf_pooled_r2_summary.csv"), id.vars = "response",
           variable.name = "scope", value.name = "R2_unfiltered")
uf[, scope := as.character(scope)]

scopes <- c(years, "overall")
long <- rbindlist(lapply(cats, function(k) {
  sub <- slim[lc == k]
  rbindlist(lapply(resp, function(rr) {
    per <- rbindlist(lapply(years, function(y) {
      s <- sub[yr == as.integer(y)]
      data.table(scope = y, R2_filtered = r2_of(s[[paste0("obs_", rr)]], s[[paste0("pred_", rr)]]), N = nrow(s))
    }))
    ov <- data.table(scope = "overall",
                     R2_filtered = r2_of(sub[[paste0("obs_", rr)]], sub[[paste0("pred_", rr)]]), N = nrow(sub))
    cbind(landcover = k, response = rr, rbind(per, ov))
  }))
}))
long <- merge(long, uf, by = c("response", "scope"), all.x = TRUE)
long[, delta := round(R2_filtered - R2_unfiltered, 3)]
long[, response := factor(response, levels = resp)]
long[, scope := factor(scope, levels = scopes)]
setorder(long, landcover, response, scope)
fwrite(long, "results/wisc8_r2_by_category.csv")

# --- emit ready-to-read markdown tables (filtered (unfiltered)) -------------
sep <- paste0("|", paste(rep("---", length(scopes) + 1), collapse = "|"), "|")
for (k in cats) {
  sub  <- long[landcover == k]
  ntot <- sub[scope == "overall", N][1]
  w    <- dcast(sub, response ~ scope, value.var = "R2_filtered")[match(resp, response)]
  uw   <- dcast(sub, response ~ scope, value.var = "R2_unfiltered")[match(resp, response)]
  cat(sprintf("\n#### %s  (N = %s)\n", k, format(ntot, big.mark = ",")))
  cat("| variable | ", paste(scopes, collapse = " | "), " |\n", sep = "")
  cat(sep, "\n", sep = "")
  for (i in seq_along(resp)) {
    cells <- vapply(scopes, function(sc)
      if (is.na(w[[sc]][i])) "NA" else sprintf("%.3f (%.3f)", w[[sc]][i], uw[[sc]][i]), character(1))
    cat("| ", resp[i], " | ", paste(cells, collapse = " | "), " |\n", sep = "")
  }
}
cat("\nsaved -> results/wisc8_r2_by_category.csv\n")
