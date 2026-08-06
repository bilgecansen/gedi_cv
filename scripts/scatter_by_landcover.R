# =============================================================================
# Faceted scatter of predicted vs observed for one response variable (2021),
# one panel per wisc8 landcover class (water excluded), with each class's OLS
# fit plus the overall fit and the 1:1 line. Points subsampled for legibility;
# regression lines are fit on ALL points.
#   Response variable via env var RESP (default pavd_0_5), e.g. RESP=cover.
#   Output: figures/scatter_<resp>_2021_faceted.png
# Run from the project root.
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(terra); library(ggplot2) })

yr   <- "2021"
resp <- Sys.getenv("RESP", "pavd_0_5")
cap  <- 8000                                     # points drawn per class (lines use all)
set.seed(1)

# validated 8-hue palette (dataviz skill, light mode); water is dropped below
pal <- c(water="#2a78d6", other="#eb6834", agriculture="#1baf7a", hay="#eda100",
         grassland="#e87ba4", oak="#008300", central.hardwoods="#4a3aa7",
         other.forest="#e34948")
keep_cats <- c("other","agriculture","hay","grassland","oak",
               "central.hardwoods","other.forest")   # water excluded

# --- data: predictions + landcover class ------------------------------------
d <- as.data.table(readRDS(sprintf("results/predictions_%s.rds", yr)))
r <- rast("data/wisc8.tif")
vp <- project(vect(as.data.frame(d[, .(Longitude, Latitude)]),
                   geom = c("Longitude", "Latitude"), crs = "EPSG:4326"), crs(r))
d[, lc := as.character(terra::extract(r, vp)[[2]])]
setnames(d, c(paste0("obs_", resp), paste0("pred_", resp)), c("obs", "pred"))
d <- d[lc %in% keep_cats & is.finite(obs) & is.finite(pred)]
d[, lc := factor(lc, levels = keep_cats)]

# --- OLS fits (pred ~ obs) on ALL points: per class + overall ---------------
coefs <- d[, { m <- lm(pred ~ obs); .(intercept = coef(m)[1], slope = coef(m)[2]) }, by = lc]
mo <- lm(pred ~ obs, data = d); a0 <- coef(mo)[1]; b0 <- coef(mo)[2]

M    <- as.numeric(quantile(d$obs, 0.999))
samp <- d[, .SD[sample(.N, min(.N, cap))], by = lc]

p <- ggplot(samp, aes(obs, pred)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey60", linetype = "dotted", linewidth = 0.4) +
  geom_point(aes(colour = lc), alpha = 0.25, size = 0.5) +
  geom_abline(intercept = a0, slope = b0, colour = "black", linewidth = 0.9, linetype = "dashed") +
  geom_abline(data = coefs, aes(intercept = intercept, slope = slope, colour = lc), linewidth = 1) +
  scale_colour_manual(values = pal, guide = "none") +
  facet_wrap(~ lc, ncol = 4) +
  coord_fixed(xlim = c(0, M), ylim = c(0, M), expand = FALSE) +
  labs(title    = sprintf("%s: predicted vs observed by landcover - %s", resp, yr),
       subtitle = "coloured = class OLS fit; black dashed = overall fit; grey dotted = 1:1",
       x = sprintf("observed %s", resp), y = sprintf("predicted %s", resp),
       caption = sprintf("water excluded; n = %s points; up to %s per class shown; OLS fit on all points",
                         format(nrow(d), big.mark = ","), format(cap, big.mark = ","))) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"))

outfile <- sprintf("figures/scatter_%s_2021_faceted.png", resp)
ggsave(outfile, p, width = 13, height = 7, dpi = 150)
cat("saved ->", outfile, "\n")
print(coefs); cat(sprintf("overall: intercept=%.4f slope=%.4f\n", a0, b0))
