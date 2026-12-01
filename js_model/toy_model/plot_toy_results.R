# =============================================================================
# plot_toy_results.R: figures and checks for the toy model run
#
# Run after run_toy_model.R:   Rscript plot_toy_results.R
#
# Writes:
#   Figures/<species>.png        8-panel map walkthrough for each species
#   Figures/aoh_summary.png      AOH today vs each 2100 scenario, all species
#   Results/summary_all_species.csv
# and stops with an error if any of the checks at the bottom fail.
#
# Raster layer order is set by run_toy_model.R (processSpecies):
#   base_maps.tif : 1 current_bioclim, 2 current_habitat, 3 current_aoh
#   scenario_k.tif: 1 aoh
# =============================================================================

suppressPackageStartupMessages({
  library(terra)
})

args_file <- grep("^--file=", commandArgs(FALSE), value = TRUE)
toyDir <- if (length(args_file)) dirname(normalizePath(sub("^--file=", "", args_file))) else getwd()
dataDir <- file.path(toyDir, "Data")
sppRoot <- file.path(toyDir, "Results", "2100", "bird_summer", "Species")
figDir  <- file.path(toyDir, "Figures")
dir.create(figDir, showWarnings = FALSE)

# Must match the scenario order in run_toy_model.R
scenarios <- c("BAU", "Nature protection", "Reforestation", "Bioenergy")

params <- read.csv(file.path(dataDir, "truth", "species_params.csv"))
cell_km2 <- 25                                     # 5 km x 5 km equal-area pixels
countries <- vect(file.path(dataDir, "countries_iso3.shp"))
countries <- countries[countries$nev_name != "Antarctica", ]

pal  <- hcl.colors(60, "YlGn", rev = TRUE)
dpal <- hcl.colors(60, "Blue-Red 3", rev = TRUE)  # red = loss, blue = gain
panel <- function(r, title, col = pal, lim = c(0, 1)) {
  plot(r, col = col, range = lim, main = title, axes = FALSE, mar = c(0.5, 0.5, 2.2, 3.5),
       cex.main = 0.95, plg = list(cex = 0.7))
  lines(countries, col = "grey55", lwd = 0.6)
}
km2 <- function(x) format(round(x * cell_km2), big.mark = ",")

summary_rows <- list()
checks <- list()

for (i in seq_len(nrow(params))) {
  spp   <- params$name[i]
  spp_o <- sub(" ", "_", spp)
  sppDir <- file.path(sppRoot, spp_o)
  if (!file.exists(file.path(sppDir, "range_change_0.csv"))) {
    checks[[paste(spp, "has results")]] <- FALSE
    next
  }
  checks[[paste(spp, "has results")]] <- TRUE

  rc    <- read.csv(file.path(sppDir, "range_change_0.csv"))
  base  <- rast(file.path(sppDir, "base_maps.tif"))
  scen  <- lapply(seq_along(scenarios), function(k) rast(file.path(sppDir, paste0("scenario_", k, ".tif"))))
  truth <- rast(file.path(dataDir, "truth", paste0(spp, "_truth.tif")))
  occ   <- read.csv(file.path(dataDir, "bird_summer_csvs3", paste0(spp, ".csv")))
  buf500 <- vect(file.path(dataDir, "bird_summer_csvs3", paste0(spp, "_500.shp")))

  bioclim <- base[[1]]; habitat <- base[[2]]; aoh_now <- base[[3]]
  aoh_scen <- lapply(scen, function(r) r[[1]])
  change   <- lapply(aoh_scen, function(r) r - aoh_now)        # 2100 scenario - today
  lim <- max(sapply(change, function(r) max(abs(minmax(r)), na.rm = TRUE)))

  # ---- Map walkthrough --------------------------------------------------------
  png(file.path(figDir, paste0(spp_o, ".png")), width = 2400, height = 1250, res = 150)
  par(mfrow = c(2, 4), oma = c(0, 0, 2.5, 0))
  panel(mask(truth[["true_suitability"]], buf500), "TRUE climatic suitability\n(simulated; occurrences + range polygon)")
  points(occ$decimalLongitude, occ$decimalLatitude, pch = 16, cex = 0.35, col = "#00000088")
  lines(buf500, col = "blue", lwd = 1.2)
  panel(bioclim, "Maxent bioclimatic range\n(current climate)")
  panel(habitat, "Current habitat suitability\n(land cover x habitat scores)")
  panel(aoh_now, sprintf("Current AOH = bioclim x habitat\n%s km2", km2(rc$current_aoh)))
  for (k in seq_along(scenarios)) {
    a <- rc[[paste0("scenario_", k, "_aoh")]]
    panel(change[[k]], sprintf("2100 %s: change in AOH\n%s km2 (%+.0f%%)", scenarios[k], km2(a),
                               100 * (a / rc$current_aoh - 1)), col = dpal, lim = c(-lim, lim))
  }
  mtext(sprintf("%s (toy %s): current AOH and change by 2100 (red = loss, blue = gain)",
                spp, params$common[i]), outer = TRUE, cex = 1.15, font = 2)
  dev.off()

  # ---- Did Maxent recover the simulated niche? -------------------------------
  inside <- mask(c(truth[["true_suitability"]], bioclim), buf500)
  v <- na.omit(as.data.frame(inside))
  r_truth <- cor(v[, 1], v[, 2], method = "spearman")

  row <- data.frame(
    species = spp, type = params$common[i],
    maxent_auc = readRDS(file.path(toyDir, "saved_maxent", spp_o, "maxent_model.rds"))@results["Training.AUC", 1],
    cor_with_true_suitability = round(r_truth, 3),
    current_aoh_km2 = rc$current_aoh * cell_km2
  )
  for (k in seq_along(scenarios)) {
    row[[paste0(gsub(" ", "_", tolower(scenarios[k])), "_aoh_km2")]] <- rc[[paste0("scenario_", k, "_aoh")]] * cell_km2
  }
  summary_rows[[spp]] <- row

  # ---- Checks -------------------------------------------------------------------
  tol <- 1e-6
  in01 <- function(r) { m <- minmax(r); all(m[1, ] >= -tol & m[2, ] <= 1 + tol) }
  checks[[paste(spp, "values in [0,1]")]] <- in01(base) && all(sapply(scen, in01))
  checks[[paste(spp, "AOH <= bioclim and <= habitat")]] <-
    global(aoh_now - min(bioclim, habitat) > tol, "sum", na.rm = TRUE)[[1]] == 0
  checks[[paste(spp, "all", length(scenarios), "scenarios present")]] <-
    all(paste0("scenario_", seq_along(scenarios), "_aoh") %in% names(rc))
  checks[[paste(spp, "Maxent tracks true niche (rank cor > 0.6)")]] <- r_truth > 0.6
}

# ---- Summary across species ----------------------------------------------------
summ <- do.call(rbind, summary_rows)
rownames(summ) <- NULL
write.csv(summ, file.path(toyDir, "Results", "summary_all_species.csv"), row.names = FALSE)

png(file.path(figDir, "aoh_summary.png"), width = 1700, height = 950, res = 150)
par(mar = c(4, 5, 3, 1))
m <- t(as.matrix(summ[, grep("_aoh_km2$", names(summ))])) / 1000
colnames(m) <- paste0(summ$species, "\n(", summ$type, ")")
cols <- c("grey35", "#c0392b", "#2e7d32", "#7fb77e", "#e0a526")
barplot(m, beside = TRUE, col = cols, border = NA, las = 1,
        ylab = "Area of habitat (thousand km2)", ylim = c(0, max(m) * 1.25),
        main = "Toy model: area of habitat today and under four 2100 scenarios")
legend("topright", bty = "n", fill = cols, border = NA, cex = 0.8, ncol = 3,
       legend = c("Current", paste("2100", scenarios)))
dev.off()

print(summ, digits = 4)
cat("\nChecks:\n")
for (n in names(checks)) cat(sprintf("  [%s] %s\n", if (isTRUE(checks[[n]])) "PASS" else "FAIL", n))
if (!all(unlist(checks))) stop("Some checks failed (see above).")
message("All checks passed. Figures in ", figDir)
