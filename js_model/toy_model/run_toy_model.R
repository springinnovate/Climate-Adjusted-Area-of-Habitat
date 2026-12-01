# =============================================================================
# run_toy_model.R: the production pipeline (../base_code.R) run on toy data
#
# This file is a COPY of base_code.R. The only edits are marked "# TOY CHANGE":
#   1. the Slurm task ID defaults to 1, so it runs on a laptop
#   2. data, result and figure folders are next to this script
#   3. Maxent: with Java it fits and predicts exactly as in production and
#      also saves the model + predictions to ./saved_maxent/. Without Java
#      (or with TOY_FORCE_NO_JAVA=1) it loads those saved files instead, and
#      everything after Maxent runs as normal.
#   4. a fixed seed before background sampling, so runs are reproducible
#   5. only the overall scenario effect is computed (production's split into
#      land-use-only and climate-only effects is removed)
#   6. four 2100 scenarios: BAU, nature protection, reforestation, bioenergy
#   7. no dispersal variants: production also reports every result within the
#      strict IUCN range and a dispersal buffer (*_strict, *_taxa); removed
# Everything else, including the quirks, is production code, line for line.
#
# Usage (run make_toy_data.R first, unless Data/ is already filled):
#   Rscript run_toy_model.R
# =============================================================================

#Set up the values to inherit from the sbatch command which specifies taxa and lets you select only a subset of species
#Enables paralellization
# TOY CHANGE 1: default to task 1 (= bird/summer, the only group with toy species)
idx <- as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "1"))
# years_to_run <- c(2030, 2050, 2070, 2090)
years_to_run <- 2100L
tasks_per_year <- 220L

if (is.na(idx) || idx < 1) {
  stop('SLURM_ARRAY_TASK_ID must be a positive integer')
}

year_index <- ((idx - 1L) %/% tasks_per_year) + 1L
if (year_index > length(years_to_run)) {
  stop(paste('SLURM_ARRAY_TASK_ID', idx, 'is outside the configured year/task range'))
}
run_year <- years_to_run[[year_index]]
idx <- ((idx - 1L) %% tasks_per_year) + 1L
chunk_size <- 100


#Read in libraries
# TOY CHANGE 3a: only load rJava if Java actually works (see java_ok below)
force_no_java <- nzchar(Sys.getenv("TOY_FORCE_NO_JAVA"))
java_ok <- !force_no_java && tryCatch({
  suppressWarnings(requireNamespace("rJava", quietly = TRUE)) &&
    requireNamespace("dismo", quietly = TRUE) &&
    isTRUE(dismo::maxent(silent = TRUE))
}, error = function(e) FALSE)
if (java_ok) {
  library(rJava)
  message("Java + maxent.jar found: fitting Maxent models (and saving them to saved_maxent/).")
} else {
  message("Java/maxent.jar not available", if (force_no_java) " (TOY_FORCE_NO_JAVA set)",
          ": using the saved Maxent models and predictions in saved_maxent/.")
}
library(sp)
library(raster)
library(sf)
library(data.table)
library(stringr)
library(MASS)
library(tidyr)
library(dplyr)
library(dismo)

#These are old libraries useds
#library(rgdal)
#library(rgeos)
#library(ncdf4)


# TOY CHANGE 2: local folders next to this script (production paths kept as comments)
args_file <- grep("^--file=", commandArgs(FALSE), value = TRUE)
toyDir <- if (length(args_file)) dirname(normalizePath(sub("^--file=", "", args_file))) else getwd()

#Data Directory
# dataDir <- '/scratch/gpfs/LEVINEJ/projects/nbsModel/Data'
dataDir <- file.path(toyDir, 'Data')

#Result dir
# resultDir <- file.path('/scratch/gpfs/LEVINEJ/projects/nbsModel/Results_bau_as_basline_nature_protection', as.character(run_year))
resultDir <- file.path(toyDir, 'Results', as.character(run_year))
dir.create(resultDir, recursive = TRUE, showWarnings = FALSE)

#Figure dir
# figDir <- '/scratch/gpfs/LEVINEJ/projects/nbsModel/Figures'
figDir <- file.path(toyDir, 'Figures')

# TOY CHANGE 3b: where fitted Maxent models + predictions are saved / loaded
savedDir <- file.path(toyDir, 'saved_maxent')


# Build task groups dynamically so chunk size can change without hand-editing array boundaries.
task_groups <- data.frame(
  taxa = c('mammal', 'amphibian', 'reptile', 'bird', 'bird'),
  sdm_season = c(NA, NA, NA, 'summer', 'winter'),
  csv_dir = c('mammal_csvs3', 'amphibian_csvs3', 'reptile_csvs3', 'bird_summer_csvs3', 'bird_winter_csvs3'),
  stringsAsFactors = FALSE
)

task_groups$n_species <- vapply(
  task_groups$csv_dir,
  function(dir_name) length(list.files(file.path(dataDir, dir_name), pattern = '\\.csv$')),
  integer(1)
)
task_groups$n_tasks <- ceiling(task_groups$n_species / chunk_size)
task_groups$start_idx <- cumsum(c(1L, head(task_groups$n_tasks, -1L)))
task_groups$end_idx <- cumsum(task_groups$n_tasks)

matched_group <- which(idx >= task_groups$start_idx & idx <= task_groups$end_idx)
if (!length(matched_group)) {
  stop(paste('SLURM_ARRAY_TASK_ID', idx, 'is outside the configured task range'))
}

group_id <- matched_group[1]
taxa <- task_groups$taxa[group_id]
sdm_season <- task_groups$sdm_season[group_id]
if (is.na(sdm_season)) {
  sdm_season <- NULL
}

spp_counter <- idx - task_groups$start_idx[group_id] + 1L
startSpp <- (spp_counter - 1L) * chunk_size + 1L
endSpp <- min(spp_counter * chunk_size, task_groups$n_species[group_id])


  
#Read  
  
  


run_scenario <- function(startSpp, 
                         endSpp, 
                         current_climate,
                         current_lulc,
                         scen_climate,
                         scen_lulc){
  
  

  #Read in climate data
  climStack <- brick(file.path(dataDir, current_climate))

  
  #Name management
  names(climStack) <- c('mean_temp','temp_range','mean_precip', 'cdd')
 
  #Read in extent on AOI
  aoi <- shapefile(file.path(dataDir, 'countries_iso3.shp'))
  aoi <- aoi[aoi$nev_name != 'Antarctica',]
  
  aoi <- spTransform(aoi, 
                     CRS = crs(climStack))
  
  
  #Create a single polygon
  aoi <- raster::aggregate(aoi, dissolve = T)
  
  #Clip layers
  climStack <- mask(climStack, aoi)

  
  #Read in habitat matrix and pseuedo absences - vary by taxa and breeding v non-breeding
  if(is.null(sdm_season)){
    habitatMatrix <- read.csv(file.path(dataDir, paste('iucn_', taxa, '_matrix_updated.csv', sep ='')), row.names = 1)
    pseudos <- read.csv(file.path(dataDir, paste('pseudos_', taxa, '.csv', sep ='')), row.names = 1)
    pseudo_raster <- raster(file.path(dataDir,  paste('pseudos_', taxa,  '.tif', sep ='')))
  }else{
    habitatMatrix <- read.csv(file.path(dataDir, paste('iucn_', taxa, '_matrix_updated.csv', sep ='')), row.names = 1)
    pseudos <- read.csv(file.path(dataDir, paste('pseudos_', taxa, '_', sdm_season, '.csv', sep ='')), row.names = 1)
    pseudo_raster <- raster(file.path(dataDir, paste('pseudos_', taxa, '_', sdm_season, '.tif', sep ='')))
    
  }
  
  #Clip spatial bias raster
  pseudo_raster <- mask(pseudo_raster, aoi)
  

  
  #drop marginally suitable habitat
  habitatMatrix[habitatMatrix == 0.5] <- 0
  
  #Set major importance to 1s
  habitatMatrix[habitatMatrix > 1] <- 1
  

  
  #Read in habitat layers and name them
  esa_layers <- stack(file.path(dataDir, current_lulc))
  habitatTypes <- read.csv(file.path(dataDir, 'lulc_names.csv'), row.names = 1)
  names(esa_layers) <- habitatTypes$x
  
  
  


  #Create output directories
  if(is.null(sdm_season)){
    taxa_dir <- if (taxa == 'mammal') 'mammal_new' else taxa
    dir.create(file.path(resultDir, taxa_dir), recursive = TRUE, showWarnings = FALSE)
    dir.create(file.path(resultDir, taxa_dir, 'Species'), recursive = TRUE, showWarnings = FALSE)
  }else{
    dir.create(file.path(resultDir, paste(taxa, sdm_season, sep = '_')), recursive = TRUE, showWarnings = FALSE)
    dir.create(file.path(resultDir, paste(taxa, sdm_season, sep = '_'), 'Species'), recursive = TRUE, showWarnings = FALSE)
  }
  
  
  #Function to execute for each species
  processSpecies <- function(spp){
    
    #Create species-specific directory 
    spp_o <- str_replace(spp, ' ', '_')
    if(is.null(sdm_season)){
      taxa_dir <- if (taxa == 'mammal') 'mammal_new' else taxa
      sppDir <- file.path(resultDir, taxa_dir, 'Species', spp_o)
    }else{
      sppDir <- file.path(resultDir, paste(taxa, sdm_season, sep = '_'), 'Species', spp_o)
    }
    dir.create(sppDir)
    
    #Read in gbif occs and the IUCN polygon (buffered)
    # TOY CHANGE 7: no dispersal variants, so only the buffered (_500)
    # polygon is read (production also reads the strict .shp and _disp2.shp)
    subSF <- NULL
    if(is.null(sdm_season)){
      gbifOccs <- read.csv(file.path(dataDir, paste(taxa, '_csvs3', sep =''), paste(spp, '.csv', sep = '')))
      try(subSF <- shapefile(file.path(dataDir, paste(taxa, '_csvs3', sep =''), paste(spp, '_500.shp', sep = ''))))
    }else{
      gbifOccs <- read.csv(file.path(dataDir, paste(taxa, '_', sdm_season,'_csvs3',  sep =''), paste(spp, '.csv', sep = '')))
      try(subSF <- shapefile(file.path(dataDir, paste(taxa, '_', sdm_season,'_csvs3', sep =''), paste(spp, '_500.shp', sep = ''))))
    }
    
    
    #Deal with projections (gbif occs were reprojected in pre-processing)
    subSF <- spTransform(subSF, crs(climStack))
    
    gbifOccs <- SpatialPointsDataFrame(gbifOccs[,c("decimalLongitude", "decimalLatitude")], gbifOccs)  
    crs(gbifOccs) <- crs(climStack)
    
    

    
    #Mask pseudo absence raster to buffered polygon
    pseudo_raster_clip <- mask(pseudo_raster, subSF)
    
    #Calculate number of unique pixels within the extent of the buffered shapefile
    nnnn <- pseudo_raster_clip
    nnnn[nnnn == 0] <- NA
    nnnn[nnnn > 0] <- 1
    nnnn <- cellStats(nnnn, sum)
    
    #If there are less than 10,000 pixels, change the number of pseudo-absences to take from 10,000 to half of the number of suitable pixels 
    nnnn <-  min(20000,nnnn)
    if(nnnn < 20000){nnnn <- nnnn / 2}
    
    #Randomly sample pseudo-absences with probabilisitc weighting
    # TOY CHANGE 4: reproducible background sample for each species
    set.seed(sum(utf8ToInt(spp)))
    bckrdPts <- as.data.frame(rasterToPoints(pseudo_raster_clip))
    pseudos_c <- bckrdPts[sample(nrow(bckrdPts), floor(nnnn), replace = FALSE, prob = bckrdPts[,3]), ]
    pseudos_c <- pseudos_c[,c(1:2)]
    
    
    #Mask cliamte layers to set background extent to the species' buffered shapefile
    climStack_clip <- mask(climStack, subSF)
    
    
    
    #Set up a result DF for this species
    resultDF <- data.frame(NA)
    colnames(resultDF) <- c('species')
    resultDF$species <- spp
    
    # TOY CHANGE 3c: with Java, fit + predict exactly as production and save;
    # without Java, load the saved model and prediction.
    savedSppDir <- file.path(savedDir, spp_o)
    if (java_ok) {
    #Run a maxent model
    myModel <- maxent(climStack, gbifOccs@coords, a= pseudos_c,
                      args = "responsecurves=true",
                      removeDuplicates = T)


    #Predict relative suitablitiy under various climate conditions
    current_climate <- predict(myModel, climStack_clip, args = "outputformat=logistic")

      dir.create(savedSppDir, recursive = TRUE, showWarnings = FALSE)
      saveRDS(myModel, file.path(savedSppDir, 'maxent_model.rds'))
      writeRaster(current_climate, file.path(savedSppDir, 'current_climate.tif'),
                  overwrite = TRUE, datatype = 'FLT8S')   # full precision: same results either way
    } else {
      myModel <- readRDS(file.path(savedSppDir, 'maxent_model.rds'))
      current_climate <- raster(file.path(savedSppDir, 'current_climate.tif'))
    }
    
    
    #Save rasters
    resultDF$current_bioclim <- cellStats(current_climate, sum)
   
    rasters_to_save <- stack()
    rasters_to_save <- stack(rasters_to_save, current_climate)
    
    
    #Save model results
    write.csv(myModel@results, file.path(sppDir, 'resultDF.csv'))
    
    
    # TOY CHANGE 7: production clips current_climate to the strict and
    # dispersal polygons here (current_bioclim_strict / _taxa); removed.
    
    #Loop through the current habitat classes and create a baseline area of habitat map
    current_esa <- climStack[[1]] * 0
    
    for(i in names(esa_layers)){
      if(habitatMatrix[spp, i] > 0){
        current_esa <- sum(current_esa, (esa_layers[[i]] * habitatMatrix[spp, i]), na.rm = T)
      }
    }
    current_esa <- current_esa + climStack[[1]] * 0
    current_esa <- mask(current_esa, subSF)
    rasters_to_save <- stack(rasters_to_save, current_esa)
    resultDF$current_habitat <- cellStats(current_esa, sum)
    
    
    #Save current 
    resultDF$current_aoh <- cellStats(current_esa * current_climate, sum)
    rasters_to_save <- stack(rasters_to_save, current_esa * current_climate)
    
    
    # TOY CHANGE 7: production repeats this for the dispersal polygons
    # (current_aoh_strict / _taxa); removed.
    
    scenario_habitat_maps <- c()
    for(scenario in scen_lulc){
      scenario_habitat <- climStack[[1]] * 0
      
      scenario_layers <- brick(file.path(dataDir, scenario))
      names(scenario_layers) <- names(esa_layers)
      for(i in names(esa_layers)){
        if(habitatMatrix[spp, i] > 0){
          scenario_habitat <- sum(scenario_habitat, (scenario_layers[[i]] * habitatMatrix[spp, i]), na.rm = T)
          
          
        }
        

      }
      scenario_habitat <- mask(scenario_habitat, subSF)
      
      scenario_habitat_maps <- c(scenario_habitat_maps, scenario_habitat)
      
      
    }
    
    

    climate_scenario_maps <- c()
    sc_i <- 0   # TOY CHANGE 3d: counter for naming saved scenario predictions

    for(scenario in scen_climate){
      scen_climate_layers <- brick(file.path(dataDir, scenario))
      scen_climate_layers <- mask(scen_climate_layers, subSF)
      names(scen_climate_layers) <- names(climStack)

      # TOY CHANGE 3d: predict with Java (and save), or load the saved prediction
      sc_i <- sc_i + 1
      saved_scen <- file.path(savedSppDir, paste0('scenario_climate_', sc_i, '.tif'))
      if (java_ok) {
      scen_climate_map <- predict(myModel, scen_climate_layers, args = "outputformat=logistic")
        writeRaster(scen_climate_map, saved_scen, overwrite = TRUE, datatype = 'FLT8S')
      } else {
        scen_climate_map <- raster(saved_scen)
      }
      
     
      
      
      climate_scenario_maps <- c(climate_scenario_maps, scen_climate_map)
    }
    
    

    writeRaster(rasters_to_save, file.path(sppDir, 'base_maps.tif'), overwrite = T)
    
    

    
    for(k in 1:length(scen_lulc)){
      rasters_to_save <- stack()
      # TOY CHANGE 5: production also splits each scenario into a land-use-only
      # effect (scenario land x BAU climate) and a climate-only effect
      # (scenario climate x BAU land). The toy keeps only the overall effect:
      # scenario k climate AND land use together.

      full_scen_map <- scenario_habitat_maps[[k]] * climate_scenario_maps[[k]]
      
      resultDF[,paste('scenario', as.character(k), 'aoh', sep = '_')] <- cellStats(full_scen_map, sum)
      
      rasters_to_save <- stack(rasters_to_save, full_scen_map)
      
      
      
      # TOY CHANGE 7: dispersal versions (aoh_strict / aoh_taxa) removed.
      
      writeRaster(rasters_to_save, file.path(sppDir, paste('scenario_', as.character(k), '.tif', sep ='')), overwrite = T)
      
    }
    

    
    
    
    
    
    #Save the species result DF
    write.csv(resultDF, file.path(sppDir, 'range_change_0.csv'))
    
    
  }  
  
  #Get the list of species to loop through depending on taxa nd breeding or non-breeding
  if(is.null(sdm_season)){
    csv_files <- list.files(file.path(dataDir, paste(taxa, '_csvs3', sep ='')), pattern = '*.csv')
    sppNames <- str_replace(csv_files, '.csv', '')
  }else{
    csv_files <- list.files(file.path(dataDir,paste(taxa, '_', sdm_season, '_csvs3', sep ='')), pattern = '*.csv')
    sppNames <- str_replace(csv_files, '.csv', '')
  }
  
  #Iterate through species
  for(spp_o in sppNames[startSpp:endSpp]){
    try(processSpecies(spp_o))
    print(spp_o)
  }
  
}


#Execute code - inherit commands from sbatch job to determine taxa and stat and end species
#this enables the paralellizaion of the code                 
# run_scenario(
#   startSpp, endSpp,
#   "currentClimate_ipcc.tif",
#   "gcam_base_iucn_v2.tif",
#   c(
#     "clim_bau_simple.tif",
#     "ssp_simple_20.tif", "ssp_simple_20.tif", "ssp_simple_20.tif", "ssp_simple_20.tif", "ssp_simple_20.tif", "ssp_simple_20.tif",
#     "ssp_simple_15.tif", "ssp_simple_15.tif", "ssp_simple_15.tif", "ssp_simple_15.tif", "ssp_simple_15.tif", "ssp_simple_15.tif",
#     "ssp_simple_30.tif"
#   ),
#   c(
#     "gcam_bau_0_iucn_v2.tif",
#     "gcam_lulc_2p0C_0_iucn_v2.tif",   "gcam_lulc_2p0C_10_iucn_v2.tif",  "gcam_lulc_2p0C_50_iucn_v2.tif",
#     "gcam_lulc_2p0C_100_iucn_v2.tif", "gcam_lulc_2p0C_150_iucn_v2.tif", "gcam_lulc_2p0C_200_iucn_v2.tif",
#     "gcam_lulc_1p5C_0_iucn_v2.tif",   "gcam_lulc_1p5C_10_iucn_v2.tif",  "gcam_lulc_1p5C_50_iucn_v2.tif",
#     "gcam_lulc_1p5C_100_iucn_v2.tif", "gcam_lulc_1p5C_150_iucn_v2.tif", "gcam_lulc_1p5C_200_iucn_v2.tif",
#     "gcam_bau_0_iucn_v2.tif"
#   )
# )

# scenario_names <- c('BAU', '2p0C_0', '2p0C_10', '2p0C_50', '2p0C_100', '2p0C_150', '2p0C_200')
# scenario_climate <- c(
#   file.path('climate prep input', paste0('clim_BAU_', run_year, '.tif')),
#   rep(file.path('climate prep input', paste0('clim_2C_', run_year, '.tif')), 6)
# )
# scenario_lulc <- file.path(
#   'land prep input',
#   scenario_names,
#   paste0('iucn_lulc_', scenario_names, '_', run_year, '.tif')
# )
# 
# run_scenario(
#   startSpp, endSpp,
#   "currentClimate_ipcc.tif",
#   "gcam_base_iucn_v2.tif",
#   scenario_climate,
#   scenario_lulc
# )                    
# 
# 

# TOY CHANGE 6: four 2100 scenarios instead of production's two.
#   1 BAU, 2 nature protection (as in production), 3 reforestation, 4 bioenergy
# Each scenario has its own climate and land-use file; scenario k's results
# are the columns scenario_k_* in range_change_0.csv.
scenario_names <- c('BAU', 'nature_protection', 'reforestation', 'bioenergy')
scenario_climate <- c(
  file.path('climate prep input', paste0('clim_BAU_', run_year, '.tif')),
  file.path('climate prep input', paste0('clim_natureprotect_', run_year, '.tif')),
  file.path('climate prep input', paste0('clim_reforestation_', run_year, '.tif')),
  file.path('climate prep input', paste0('clim_bioenergy_', run_year, '.tif'))
)
# Scenario labels remain unchanged because filenames use BAU, not its folder name.
scenario_land_folders <- c('BAU_fixed_for_nature_protection', 'nature_protection',
                           'reforestation', 'bioenergy')
scenario_lulc <- file.path(
  'land prep input',
  scenario_land_folders,
  paste0('iucn_lulc_', scenario_names, '_', run_year, '.tif')
)
stopifnot(identical(scenario_names, c('BAU', 'nature_protection', 'reforestation', 'bioenergy')))

required_scenario_files <- file.path(dataDir, c(scenario_climate, scenario_lulc))
missing_scenario_files <- required_scenario_files[!file.exists(required_scenario_files)]
if(length(missing_scenario_files)){
  stop(paste('Missing scenario input files:', paste(missing_scenario_files, collapse = ', ')))
}

run_scenario(
  startSpp, endSpp,
  "currentClimate_ipcc.tif",
  "gcam_base_iucn_v2.tif",
  scenario_climate,
  scenario_lulc
)
