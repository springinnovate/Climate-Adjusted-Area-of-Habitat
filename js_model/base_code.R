#Set up the values to inherit from the sbatch command which specifies taxa and lets you select only a subset of species
#Enables paralellization
idx <- as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID"))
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
library(rJava)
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


#Data Directory 
dataDir <- '/scratch/gpfs/LEVINEJ/projects/nbsModel/Data'

#Result dir
# resultDir <- file.path('/scratch/gpfs/LEVINEJ/projects/nbsModel/Results_bau_as_basline_timeline', run_year)
resultDir <- file.path('/scratch/gpfs/LEVINEJ/projects/nbsModel/Results_bau_as_basline_nature_protection', as.character(run_year))
dir.create(resultDir, recursive = TRUE, showWarnings = FALSE)

#Figure dir
figDir <- '/scratch/gpfs/LEVINEJ/projects/nbsModel/Figures'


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
    subSF <- NULL
    subSF_strict <- NULL
    subSF_disp <- NULL
    if(is.null(sdm_season)){
      gbifOccs <- read.csv(file.path(dataDir, paste(taxa, '_csvs3', sep =''), paste(spp, '.csv', sep = '')))
      try(subSF <- shapefile(file.path(dataDir, paste(taxa, '_csvs3', sep =''), paste(spp, '_500.shp', sep = ''))))
      try(subSF_strict <- shapefile(file.path(dataDir, paste(taxa, '_csvs3', sep =''), paste(spp, '.shp', sep = ''))))
      try(subSF_disp <- shapefile(file.path(dataDir, paste(taxa, '_csvs3', sep =''), paste(spp, '_disp2.shp', sep = ''))))
    }else{
      gbifOccs <- read.csv(file.path(dataDir, paste(taxa, '_', sdm_season,'_csvs3',  sep =''), paste(spp, '.csv', sep = '')))
      try(subSF <- shapefile(file.path(dataDir, paste(taxa, '_', sdm_season,'_csvs3', sep =''), paste(spp, '_500.shp', sep = ''))))
      try(subSF_strict <- shapefile(file.path(dataDir, paste(taxa, '_', sdm_season,'_csvs3', sep =''), paste(spp, '.shp', sep = ''))))
      try(subSF_disp <- shapefile(file.path(dataDir, paste(taxa, '_', sdm_season,'_csvs3', sep =''), paste(spp, '_disp2.shp', sep = ''))))
    }
    
    
    #Deal with projections (gbif occs were reprojected in pre-processing)
    subSF <- spTransform(subSF, crs(climStack))
    subSF_strict <- spTransform(subSF_strict, crs(climStack))
    subSF_disp <- spTransform(subSF_disp, crs(climStack))
    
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
    bckrdPts <- as.data.frame(rasterToPoints(pseudo_raster_clip))
    pseudos_c <- bckrdPts[sample(nrow(bckrdPts), floor(nnnn), replace = FALSE, prob = bckrdPts[,3]), ]
    pseudos_c <- pseudos_c[,c(1:2)]
    
    
    #Mask cliamte layers to set background extent to the species' buffered shapefile
    climStack_clip <- mask(climStack, subSF)
    
    
    
    #Set up a result DF for this species
    resultDF <- data.frame(NA)
    colnames(resultDF) <- c('species')
    resultDF$species <- spp
    
    #Run a maxent model
    myModel <- maxent(climStack, gbifOccs@coords, a= pseudos_c,
                      args = "responsecurves=true",
                      removeDuplicates = T)
    
    
    #Predict relative suitablitiy under various climate conditions 
    current_climate <- predict(myModel, climStack_clip, args = "outputformat=logistic")
    
    
    #Save rasters
    resultDF$current_bioclim <- cellStats(current_climate, sum)
   
    rasters_to_save <- stack()
    rasters_to_save <- stack(rasters_to_save, current_climate)
    
    
    #Save model results
    write.csv(myModel@results, file.path(sppDir, 'resultDF.csv'))
    
    
    #Clip for dispersal assumptions
    strict_disp_current <- mask(current_climate, subSF_strict)
    taxa_disp_current <- mask(current_climate, subSF_disp)
    
    #Save results
    resultDF$current_bioclim_strict <- cellStats(strict_disp_current, sum)
    rasters_to_save <- stack(rasters_to_save, strict_disp_current)
    
    resultDF$current_bioclim_taxa <- cellStats(taxa_disp_current, sum)
    rasters_to_save <- stack(rasters_to_save, taxa_disp_current)
    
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
    
    
    #Do same for dispersal scenarios
    resultDF$current_aoh_strict <- cellStats(current_esa * strict_disp_current, sum)
    rasters_to_save <- stack(rasters_to_save, current_esa * strict_disp_current)
    
    
    resultDF$current_aoh_taxa <- cellStats(current_esa * taxa_disp_current, sum)
    rasters_to_save <- stack(rasters_to_save, current_esa * taxa_disp_current)
    
    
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
      
      
      #Save to DF and save raster for dispersal sceanrios
      
    }
    
    

    climate_scenario_maps <- c()
    
    for(scenario in scen_climate){
      scen_climate_layers <- brick(file.path(dataDir, scenario))
      scen_climate_layers <- mask(scen_climate_layers, subSF)
      names(scen_climate_layers) <- names(climStack)
      
      scen_climate_map <- predict(myModel, scen_climate_layers, args = "outputformat=logistic")
      
     
      
      
      climate_scenario_maps <- c(climate_scenario_maps, scen_climate_map)
    }
    
    

    writeRaster(rasters_to_save, file.path(sppDir, 'base_maps.tif'), overwrite = T)
    
    

    
    for(k in 1:length(scen_lulc)){
      rasters_to_save <- stack()
      # Scenario 1 is corrected BAU; loaded from the first scen_lulc input.
      vary_lulc <- scenario_habitat_maps[[k]] * climate_scenario_maps[[1]]
      vary_clim <- climate_scenario_maps[[k]] * scenario_habitat_maps[[1]] 

      
      
      rasters_to_save <- stack(rasters_to_save, vary_lulc)
      rasters_to_save <- stack(rasters_to_save, vary_clim)
      
      
      resultDF[,paste('scenario', as.character(k), 'habitat', sep = '_')] <- cellStats(vary_lulc, sum)
      resultDF[,paste('scenario', as.character(k), 'bioclim', sep = '_')] <- cellStats(vary_clim, sum)
      
      vary_lulc_strict <- mask(vary_lulc, subSF_strict)
      vary_lulc_taxa <- mask(vary_lulc, subSF_disp)
      resultDF[,paste('scenario', as.character(k), 'habitat_strict', sep = '_')] <- cellStats(vary_lulc_strict, sum)
      resultDF[,paste('scenario', as.character(k), 'habitat_taxa', sep = '_')] <- cellStats(vary_lulc_taxa, sum)
      
      rasters_to_save <- stack(rasters_to_save, vary_lulc_strict)
      rasters_to_save <- stack(rasters_to_save, vary_lulc_taxa)
      
      

      vary_clim_strict <- mask(vary_clim, subSF_strict)
      vary_clim_taxa <- mask(vary_clim, subSF_disp)
      resultDF[,paste('scenario', as.character(k), 'bioclim_strict', sep = '_')] <- cellStats(vary_clim_strict, sum)
      resultDF[,paste('scenario', as.character(k), 'bioclim_taxa', sep = '_')] <- cellStats(vary_clim_taxa, sum)
      
      
      rasters_to_save <- stack(rasters_to_save, vary_clim_strict)
      rasters_to_save <- stack(rasters_to_save, vary_clim_taxa)
      
      
      
      full_scen_map <- scenario_habitat_maps[[k]] * climate_scenario_maps[[k]]
      
      resultDF[,paste('scenario', as.character(k), 'aoh', sep = '_')] <- cellStats(full_scen_map, sum)
      
      rasters_to_save <- stack(rasters_to_save, full_scen_map)
      
      
      
      full_scen_map_strict <- mask(full_scen_map, subSF_strict)
      full_scen_map_taxa <- mask(full_scen_map, subSF_disp)
      
      resultDF[,paste('scenario', as.character(k), 'aoh_strict', sep = '_')] <- cellStats(full_scen_map_strict, sum)
      resultDF[,paste('scenario', as.character(k), 'aoh_taxa', sep = '_')] <- cellStats(full_scen_map_taxa, sum)
   
      rasters_to_save <- stack(rasters_to_save, full_scen_map_strict)
      rasters_to_save <- stack(rasters_to_save, full_scen_map_taxa)
      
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

# Scenario 1 is BAU and scenario 2 is nature protection, both in 2100.
scenario_names <- c('BAU', 'nature_protection')
scenario_climate <- c(
  file.path('climate prep input', paste0('clim_BAU_', run_year, '.tif')),
  file.path('climate prep input', paste0('clim_natureprotect_', run_year, '.tif'))
)
# BAU is scenario 1: use its corrected land layers for both baseline effects.
# Scenario labels remain unchanged because filenames use BAU, not its folder name.
scenario_land_folders <- c('BAU_fixed_for_nature_protection', 'nature_protection')
scenario_lulc <- file.path(
  'land prep input',
  scenario_land_folders,
  paste0('iucn_lulc_', scenario_names, '_', run_year, '.tif')
)
stopifnot(identical(scenario_names, c('BAU', 'nature_protection')))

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
