# =============================================================================
# make_toy_data.R: simulate every input that base_code.R reads
#
# Writes a small made-up "world" into ./Data using the SAME file names and
# folder layout as the cluster data (/scratch/gpfs/LEVINEJ/projects/nbsModel/Data),
# so run_toy_model.R can run the production code with almost no changes.
#
#   Data/
#     countries_iso3.shp              land outline (field nev_name), incl. a fake "Antarctica"
#     currentClimate_ipcc.tif         4 layers: mean_temp, temp_range, mean_precip, cdd
#     gcam_base_iucn_v2.tif           current land cover, fraction of each pixel in 6 classes
#     lulc_names.csv                  class names (column x)
#     iucn_bird_matrix_updated.csv    species x class habitat scores (0 / 0.5 / 1 / 2)
#     pseudos_bird_summer.tif/.csv    sampling-bias surface used to draw background points
#     bird_summer_csvs3/              per species: <spp>.csv (occurrences) and
#                                     <spp>_500.shp (buffered range = the modelling extent)
#     climate prep input/             clim_<scenario>_2100.tif for the 4 scenarios:
#                                     BAU, natureprotect, reforestation, bioenergy
#     land prep input/                BAU_fixed_for_nature_protection/iucn_lulc_BAU_2100.tif
#                                     nature_protection/iucn_lulc_nature_protection_2100.tif
#                                     reforestation/iucn_lulc_reforestation_2100.tif
#                                     bioenergy/iucn_lulc_bioenergy_2100.tif
#     truth/                          the "true" simulated niche of each species
#                                     (not used by the model; used to check it)
#
# Fully reproducible (fixed seed); runs in a few seconds.  Usage:
#   Rscript make_toy_data.R
# =============================================================================

suppressPackageStartupMessages({
  library(terra)
  library(sf)
})

# Run relative to this script's folder
args_file <- grep("^--file=", commandArgs(FALSE), value = TRUE)
toyDir <- if (length(args_file)) dirname(normalizePath(sub("^--file=", "", args_file))) else getwd()
dataDir <- file.path(toyDir, "Data")
dir.create(dataDir, showWarnings = FALSE)
set.seed(42)

# ---- Grid ------------------------------------------------------------------------
# 200 x 200 cells of 5 km = a 1,000 km square, equal-area (Mollweide) so that
# summing pixel values gives an area: 1 pixel = 25 km2.
toy_crs <- "+proj=moll +lon_0=0 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"
ncell_side <- 200; res_m <- 5000
x0 <- 0; y0 <- 4500000
tmpl <- rast(nrows = ncell_side, ncols = ncell_side,
             xmin = x0, xmax = x0 + ncell_side * res_m,
             ymin = y0, ymax = y0 + ncell_side * res_m, crs = toy_crs)

xn <- init(tmpl, "x"); xn <- (xn - x0) / (ncell_side * res_m)   # 0 (west) -> 1 (east)
yn <- init(tmpl, "y"); yn <- (yn - y0) / (ncell_side * res_m)   # 0 (south) -> 1 (north)

# Smooth random field with mean 0, sd 1; sigma_km sets the patch size
smooth_noise <- function(sigma_km) {
  r <- init(tmpl, function(n) rnorm(n))
  w <- focalMat(r, sigma_km * 1000, "Gauss")
  r <- focal(r, w, fun = "sum", na.rm = TRUE, expand = TRUE)
  (r - global(r, "mean")[[1]]) / global(r, "sd")[[1]]
}
rescale01 <- function(r) {
  m <- minmax(r)
  (r - m[1]) / (m[2] - m[1])
}

# ---- Land outline (countries_iso3.shp) -----------------------------------------
# A lumpy continent: a radial dome plus noise, thresholded.
dist_c <- sqrt((xn - 0.5)^2 + (yn - 0.5)^2)
landfield <- (0.42 - dist_c) + 0.06 * smooth_noise(60)
land <- classify(landfield > 0, cbind(0, NA))
land_poly <- as.polygons(land) |> st_as_sf() |> st_union() |> st_sf()
land_poly <- st_cast(land_poly, "POLYGON")
land_poly <- land_poly[which.max(st_area(land_poly)), ]       # keep main continent

# Split into two "countries" along a north-south line
mid_x <- x0 + 0.5 * ncell_side * res_m
west <- st_as_sfc(st_bbox(c(xmin = x0, xmax = mid_x, ymin = y0, ymax = y0 + 1e6), crs = toy_crs))
east <- st_as_sfc(st_bbox(c(xmin = mid_x, xmax = x0 + 1e6, ymin = y0, ymax = y0 + 1e6), crs = toy_crs))
polys_only <- function(g) st_union(st_collection_extract(st_make_valid(g), "POLYGON"))
c_west <- polys_only(st_intersection(st_geometry(land_poly), west))
c_east <- polys_only(st_intersection(st_geometry(land_poly), east))
# A small "Antarctica" polygon in the south-west corner. It's only there so
# production's Antarctica filter (base_code.R line 109) has something to drop.
# The toy rasters have no data there.
antarctica <- st_as_sfc(st_bbox(c(xmin = x0 + 20000, xmax = x0 + 90000,
                                  ymin = y0 + 20000, ymax = y0 + 80000), crs = toy_crs))
countries <- st_sf(
  iso3     = c("WST", "EST", "ATA"),
  nev_name = c("Westland", "Eastland", "Antarctica"),
  geometry = c(c_west, c_east, antarctica)
)
st_write(countries, file.path(dataDir, "countries_iso3.shp"), delete_dsn = TRUE, quiet = TRUE)
land_mask <- rasterize(vect(countries[countries$nev_name != "Antarctica", ]), tmpl)

# ---- Current climate (currentClimate_ipcc.tif) ---------------------------------
# Like the real inputs, every toy raster is NA over the sea. This matters:
# production masks CURRENT climate and habitat to land, but not the SCENARIO
# layers. If scenario rasters had values over the sea, the sea pixels inside
# the 150 km buffer would inflate scenario AOH.
elev <- rescale01(smooth_noise(80))                                 # fake topography
sea <- ifel(is.na(land_mask), 1, NA)
inland <- distance(sea)                                             # distance from the sea
inland <- rescale01(mask(inland, land_mask))
inland[is.na(inland)] <- 0

mean_temp   <- 24 - 14 * yn - 6 * elev + 1.0 * smooth_noise(40)        # deg C
temp_range  <- 14 + 16 * inland + 2 * smooth_noise(50)                  # deg C
mean_precip <- 1700 - 1200 * xn + 300 * elev + 120 * smooth_noise(40)   # mm / yr
cdd         <- 140 - 0.07 * mean_precip + 8 * smooth_noise(40)          # dry days
cdd         <- clamp(cdd, lower = 5)

climStack <- c(mean_temp, temp_range, mean_precip, cdd)
names(climStack) <- c("mean_temp", "temp_range", "mean_precip", "cdd")
writeRaster(mask(climStack, land_mask), file.path(dataDir, "currentClimate_ipcc.tif"), overwrite = TRUE)

# ---- Current land cover (gcam_base_iucn_v2.tif + lulc_names.csv) --------------
lulc_classes <- c("forest", "shrubland", "grassland", "wetland", "arable", "urban")

# A few "cities" that urban cover and sampling effort cluster around
city_xy <- cbind(x = x0 + c(0.35, 0.62, 0.45, 0.70) * 1e6,
                 y = y0 + c(0.40, 0.55, 0.70, 0.30) * 1e6)
city <- init(tmpl, 0)
for (i in seq_len(nrow(city_xy))) {
  d <- sqrt((init(tmpl, "x") - city_xy[i, 1])^2 + (init(tmpl, "y") - city_xy[i, 2])^2)
  city <- city + exp(-(d / 70000)^2)
}
city <- clamp(city, upper = 1)

precip_n <- rescale01(mean_precip)
temp_n   <- rescale01(mean_temp)
logits <- rast(list(
  forest    =  2.5 * precip_n + 0.8 * smooth_noise(25),
  shrubland =  1.8 * (1 - precip_n) - 0.3 + 0.8 * smooth_noise(25),
  grassland =  1.2 * (1 - precip_n) + 0.6 * elev + 0.8 * smooth_noise(25),
  wetland   = -0.6 + 1.4 * precip_n * (1 - elev) + 1.2 * smooth_noise(15),
  arable    =  1.5 * temp_n * (1 - elev) + 0.8 * smooth_noise(25),
  urban     = -3.5 + 6 * city
))
softmax <- function(l, k = 2.2) {            # fractions in each pixel that add to 1
  e <- exp(k * l)
  e / sum(e)
}
lulc_current <- softmax(logits)
names(lulc_current) <- lulc_classes
writeRaster(mask(lulc_current, land_mask), file.path(dataDir, "gcam_base_iucn_v2.tif"), overwrite = TRUE)
write.csv(data.frame(x = lulc_classes), file.path(dataDir, "lulc_names.csv"))   # row.names col, as production reads it

# ---- Scenario land cover ----------------------------------------------------------
# convert(): move a fraction of forest + grassland to arable (2/3) and urban (1/3)
convert <- function(l, frac) {
  lost_f <- l[["forest"]] * frac
  lost_g <- l[["grassland"]] * frac
  lost <- lost_f + lost_g
  l[["forest"]]    <- l[["forest"]] - lost_f
  l[["grassland"]] <- l[["grassland"]] - lost_g
  l[["arable"]]    <- l[["arable"]] + lost * 2 / 3
  l[["urban"]]     <- l[["urban"]] + lost * 1 / 3
  l
}
# BAU: heavy conversion, strongest near cities
lulc_bau <- convert(lulc_current, frac = 0.20 + 0.40 * city)

# Nature protection: light conversion, and inside a protected block in the
# wet west, half the arable land goes back to forest
lulc_np <- convert(lulc_current, frac = 0.05 + 0.10 * city)
pa <- (xn > 0.18 & xn < 0.42 & yn > 0.45 & yn < 0.75)
restored <- lulc_np[["arable"]] * 0.5 * pa
lulc_np[["arable"]] <- lulc_np[["arable"]] - restored
lulc_np[["forest"]] <- lulc_np[["forest"]] + restored

# Reforestation: tree planting on open land. Up to 50% of grassland,
# shrubland and arable becomes forest, more in the wetter west.
lulc_refor <- lulc_current
refor_frac <- 0.10 + 0.40 * precip_n
planted <- 0
for (cl in c("grassland", "shrubland", "arable")) {
  moved <- lulc_refor[[cl]] * refor_frac
  lulc_refor[[cl]] <- lulc_refor[[cl]] - moved
  planted <- planted + moved
}
lulc_refor[["forest"]] <- lulc_refor[["forest"]] + planted

# Bioenergy: climate mitigation through energy crops. Forest, grassland and
# shrubland are cleared for arable (bioenergy) land, more in the warm south.
lulc_bioe <- lulc_current
bioe_frac <- 0.15 + 0.35 * temp_n
cleared <- 0
for (cl in c("forest", "grassland", "shrubland")) {
  moved <- lulc_bioe[[cl]] * bioe_frac
  lulc_bioe[[cl]] <- lulc_bioe[[cl]] - moved
  cleared <- cleared + moved
}
lulc_bioe[["arable"]] <- lulc_bioe[["arable"]] + cleared

names(lulc_bau) <- names(lulc_np) <- names(lulc_refor) <- names(lulc_bioe) <- lulc_classes

dir.create(file.path(dataDir, "land prep input", "BAU_fixed_for_nature_protection"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(dataDir, "land prep input", "nature_protection"), recursive = TRUE, showWarnings = FALSE)
writeRaster(mask(lulc_bau, land_mask), file.path(dataDir, "land prep input", "BAU_fixed_for_nature_protection",
                                "iucn_lulc_BAU_2100.tif"), overwrite = TRUE)
writeRaster(mask(lulc_np, land_mask), file.path(dataDir, "land prep input", "nature_protection",
                               "iucn_lulc_nature_protection_2100.tif"), overwrite = TRUE)
for (sc in c("reforestation", "bioenergy")) {
  dir.create(file.path(dataDir, "land prep input", sc), recursive = TRUE, showWarnings = FALSE)
  writeRaster(mask(if (sc == "reforestation") lulc_refor else lulc_bioe, land_mask),
              file.path(dataDir, "land prep input", sc, paste0("iucn_lulc_", sc, "_2100.tif")),
              overwrite = TRUE)
}

# ---- Scenario climate -------------------------------------------------------------
make_future <- function(dT, precip_mult, cdd_mult) {
  f <- c(mean_temp + dT + 0.5 * dT * yn,        # more warming in the north
         temp_range + 0.3 * dT,
         mean_precip * precip_mult,
         cdd * cdd_mult)
  names(f) <- names(climStack)
  f
}
dir.create(file.path(dataDir, "climate prep input"), showWarnings = FALSE)
clim_bau <- make_future(dT = 3.0, precip_mult = 0.90, cdd_mult = 1.15)
clim_np  <- make_future(dT = 1.5, precip_mult = 0.97, cdd_mult = 1.05)
clim_ref <- make_future(dT = 2.0, precip_mult = 0.95, cdd_mult = 1.08)   # mitigation via forests
clim_bio <- make_future(dT = 1.5, precip_mult = 0.97, cdd_mult = 1.05)   # mitigation via bioenergy (+CCS)
writeRaster(mask(clim_bau, land_mask), file.path(dataDir, "climate prep input", "clim_BAU_2100.tif"), overwrite = TRUE)
writeRaster(mask(clim_np, land_mask),  file.path(dataDir, "climate prep input", "clim_natureprotect_2100.tif"), overwrite = TRUE)
writeRaster(mask(clim_ref, land_mask), file.path(dataDir, "climate prep input", "clim_reforestation_2100.tif"), overwrite = TRUE)
writeRaster(mask(clim_bio, land_mask), file.path(dataDir, "climate prep input", "clim_bioenergy_2100.tif"), overwrite = TRUE)

# ---- Sampling bias (pseudos_bird_summer.tif / .csv) ----------------------------
# More recording effort near cities, but every land pixel gets some.
bias <- mask(0.1 + 0.9 * rescale01(focal(city, focalMat(city, 60000, "Gauss"), "sum", expand = TRUE)), land_mask)
writeRaster(bias, file.path(dataDir, "pseudos_bird_summer.tif"), overwrite = TRUE)
# Production reads this CSV but never uses it. It's written so the read succeeds.
bias_pts <- as.data.frame(bias, xy = TRUE, na.rm = TRUE)
write.csv(bias_pts[sample(nrow(bias_pts), 2000), ], file.path(dataDir, "pseudos_bird_summer.csv"))

# ---- Species ----------------------------------------------------------------------
# The "true" niche: Gaussian in temperature and precipitation. The habitat
# scores use IUCN coding: 2 = major importance, 1 = suitable, 0.5 = marginal.
# Production recodes 0.5 -> 0 and >1 -> 1.
species <- data.frame(
  name      = c("Toyus sylvaticus", "Toyus campestris", "Toyus palustris"),
  common    = c("forest specialist", "open-country generalist", "wetland specialist"),
  temp_opt  = c(14, 19, 12),
  temp_sd   = c(2.5, 5, 3),
  prec_opt  = c(1350, 800, 1150),
  prec_sd   = c(300, 400, 280),
  n_occ     = c(300, 300, 300),
  stringsAsFactors = FALSE
)
habitatMatrix <- rbind(
  "Toyus sylvaticus" = c(forest = 2, shrubland = 0.5, grassland = 0,   wetland = 0.5, arable = 0,   urban = 0),
  "Toyus campestris" = c(forest = 0, shrubland = 1,   grassland = 2,   wetland = 0,   arable = 1,   urban = 0.5),
  "Toyus palustris"  = c(forest = 0.5, shrubland = 0, grassland = 0.5, wetland = 2,   arable = 0,   urban = 0)
)
write.csv(habitatMatrix, file.path(dataDir, "iucn_bird_matrix_updated.csv"))

csvDir <- file.path(dataDir, "bird_summer_csvs3")
truthDir <- file.path(dataDir, "truth")
unlink(csvDir, recursive = TRUE)
dir.create(csvDir, showWarnings = FALSE)
dir.create(truthDir, showWarnings = FALSE)

hab_recoded <- habitatMatrix
hab_recoded[hab_recoded == 0.5] <- 0
hab_recoded[hab_recoded > 1] <- 1

for (i in seq_len(nrow(species))) {
  sp <- species[i, ]
  spp <- sp$name

  # True climatic suitability (0-1) and true habitat
  true_suit <- exp(-0.5 * ((mean_temp - sp$temp_opt) / sp$temp_sd)^2
                   -0.5 * ((mean_precip - sp$prec_opt) / sp$prec_sd)^2)
  true_suit <- mask(true_suit, land_mask)
  true_hab  <- sum(lulc_current * hab_recoded[spp, ])
  true_aoh  <- true_suit * true_hab
  truth <- c(true_suit, true_hab, true_aoh)
  names(truth) <- c("true_suitability", "true_habitat", "true_aoh")
  writeRaster(truth, file.path(truthDir, paste0(spp, "_truth.tif")), overwrite = TRUE)

  # Range polygon (stands in for the buffered IUCN range): the largest patch
  # where true suitability > 0.3, buffered by 150 km
  core <- classify(true_suit > 0.3, cbind(0, NA))
  core <- as.polygons(core) |> st_as_sf() |> st_union() |> st_sf() |> st_cast("POLYGON")
  core <- core[which.max(st_area(core)), ]
  buf500 <- st_sf(binomial = spp, geometry = st_buffer(st_geometry(core), 150000))
  st_write(buf500, file.path(csvDir, paste0(spp, "_500.shp")), delete_dsn = TRUE, quiet = TRUE)

  # Occurrences: chance of a record = true AOH x sampling bias, jittered within the cell
  w <- as.data.frame(true_aoh * bias, xy = TRUE, na.rm = TRUE)
  names(w)[3] <- "w"
  w <- w[w$w > 0, ]
  pick <- sample(nrow(w), sp$n_occ, replace = TRUE, prob = w$w)
  occ <- data.frame(
    species          = spp,
    decimalLongitude = w$x[pick] + runif(sp$n_occ, -res_m / 2, res_m / 2),   # projected metres,
    decimalLatitude  = w$y[pick] + runif(sp$n_occ, -res_m / 2, res_m / 2)    # named as in GBIF
  )
  write.csv(occ, file.path(csvDir, paste0(spp, ".csv")), row.names = FALSE)
}
write.csv(species, file.path(truthDir, "species_params.csv"), row.names = FALSE)

message("Toy data written to ", dataDir)
