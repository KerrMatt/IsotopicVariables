# Information ----
## Authors: M R Kerr, M Sykut
## Last edit: 06-05-2025 11:00
## Summary: This code extracts human population estimates, climate data, and vegetation type for samples of specific ages and locations

# Set up ----
## Clear everything up
rm(list = ls()); gc()

## Libraries ----

### Quality of life
library(tidyverse)
library(data.table)

### Spatial
library(raster)

### Parallel
library(doParallel)

## Data load ----

### Load in deer age file:
sample.ages <- fread("Data/Isotope Data/SampleData_february2026.csv")
## NOTE: Required column names are "Lat", "Lon" and "AgeBPcal"

## CHECK COLUMN NAMES:
# Lat for latitude
# Lon for longitude
# AgeBPcal for median dated age

### Datasets, generated from the set-up code
extract.layers <- readRDS("Data/Variables_stack.RDS")
standardised.names <- readRDS("Data/Names_list.RDS")

# Fix names to be standard (lazy way)
AlFeNames <- standardised.names[[1]]
HydeNames <- standardised.names[[2]]
CHELSANames <- standardised.names[[3]]

# Process data file ----
## Extract each value for each row, regardless of age matching

# Set up parallel processing
detectCores()

### PLEASE ENSURE THE CLUSTER IS SUITABLE FOR YOUR MACHINE!!!! ###
cl <- makeCluster(20)
registerDoParallel(cl)

## Loop through deer to only keep the right value (can change this to parallel if the dataset gets >1000) ----
sample.out <- foreach(i = 1:nrow(sample.ages), .combine = rbind) %dopar% {
  
  # Take the correct row
  sample.in <- as.data.frame(sample.ages[i,])
  
  sample.median <- as.numeric(sample.in$AgeBPcal) * -1
  sample.lat <- as.numeric(sample.in$Lat)
  sample.lon <- as.numeric(sample.in$Lon)
  
  # Find out which year bin is the closest to the time window given
  AlFe.close <- which(abs(AlFeNames - sample.median) == min(abs(AlFeNames - sample.median)))
  hyde.close <- which(abs(HydeNames - sample.median) == min(abs(HydeNames - sample.median)))
  chelsa.close <- which(abs(CHELSANames - sample.median) == min(abs(CHELSANames - sample.median)))
  
  # For population, check that the year is within range and only take from the appropriate dataset
  sample.in$ALFEd <- ifelse(!is.na(sample.median) & sample.median <= max(AlFeNames) & sample.median >= min(AlFeNames), 
                            raster::extract(extract.layers$alfe.potential[[AlFe.close]], data.frame(x = sample.lon, y = sample.lat)), 
                            NA)
  sample.in$HYDEd <- ifelse(!is.na(sample.median) & sample.median >= min(HydeNames), 
                            raster::extract(extract.layers$hyde.potential[[hyde.close]], data.frame(x = sample.lon, y = sample.lat)), 
                            NA)
  
  # For climate, take the value if the age is within range
  sample.in$bio01 <- ifelse(!is.na(sample.median) & sample.median >= min(CHELSANames), 
                            raster::extract(extract.layers$bio01.potential[[chelsa.close]], data.frame(x = sample.lon, y = sample.lat)), 
                            NA)
  sample.in$bio04 <- ifelse(!is.na(sample.median) & sample.median >= min(CHELSANames), 
                            raster::extract(extract.layers$bio04.potential[[chelsa.close]], data.frame(x = sample.lon, y = sample.lat)), 
                            NA)
  sample.in$bio05 <- ifelse(!is.na(sample.median) & sample.median >= min(CHELSANames), 
                            raster::extract(extract.layers$bio05.potential[[chelsa.close]], data.frame(x = sample.lon, y = sample.lat)), 
                            NA)
  sample.in$bio06 <- ifelse(!is.na(sample.median) & sample.median >= min(CHELSANames), 
                            raster::extract(extract.layers$bio06.potential[[chelsa.close]], data.frame(x = sample.lon, y = sample.lat)), 
                            NA)
  
  sample.in$bio12 <- ifelse(!is.na(sample.median) & sample.median >= min(CHELSANames), 
                            raster::extract(extract.layers$bio12.potential[[chelsa.close]], data.frame(x = sample.lon, y = sample.lat)), 
                            NA)
  sample.in$bio13 <- ifelse(!is.na(sample.median) & sample.median >= min(CHELSANames), 
                            raster::extract(extract.layers$bio13.potential[[chelsa.close]], data.frame(x = sample.lon, y = sample.lat)), 
                            NA)
  sample.in$bio14 <- ifelse(!is.na(sample.median) & sample.median >= min(CHELSANames), 
                            raster::extract(extract.layers$bio14.potential[[chelsa.close]], data.frame(x = sample.lon, y = sample.lat)), 
                            NA)
  sample.in$bio15 <- ifelse(!is.na(sample.median) & sample.median >= min(CHELSANames), 
                            raster::extract(extract.layers$bio15.potential[[chelsa.close]], data.frame(x = sample.lon, y = sample.lat)), 
                            NA)
  
  # And the same for elevation
  sample.in$elevation <- ifelse(!is.na(sample.median) & sample.median >= min(CHELSANames), 
                                raster::extract(extract.layers$elevation.potential[[chelsa.close]], data.frame(x = sample.lon, y = sample.lat)), 
                                NA)
  
  return(sample.in)
}

stopCluster(cl)

# Process REVEALS data ----
## Metadata load ----
reveals_grid <- sf::read_sf("Data/Reveals/TERRANOVA_grids_shp/TERRANOVA_grids/TERRANOVA_grids_shp/TERRANOVA_grids.shp")
reveals_meta <- readxl::read_xlsx("Data/Reveals/TERRANOVA_GC_quality_by_TW.xlsx", sheet = 2)

## Newer 2025 Data from Kern et al 2025
reveals_kern_meta <- read.delim("Data/Reveals/Kern 2024 Update/Kern-etal_2024.tab", row.names = NULL)
reveals_kern <- read.csv("Data/Reveals/Kern 2024 Update/REV_aggregated_Kern.csv")

## Main data file location ----
### Also choose the ST
reveals.datalocation <- "Data/Reveals/TERRANOVA_RVresults_march2022/TERRA_RVresults_RPPs.st1/TERRA_RVresults_RPPs.st1/RV_mean_RPPs.st1/"

## Custom function to find the time window from reveals data ----
ranges <- list(
  c(-65, 100),
  c(100, 350),
  c(350, 700),
  c(700, 1200),
  c(1200, 1700),
  c(1700, 2200),
  c(2200, 2700),
  c(2700, 3200),
  c(3200, 3700),
  c(3700, 4200),
  c(4200, 4700),
  c(4700, 5200),
  c(5200, 5700),
  c(5700, 6200),
  c(6200, 6700),
  c(6700, 7200),
  c(7200, 7700),
  c(7700, 8200),
  c(8200, 8700),
  c(8700, 9200),
  c(9200, 9700),
  c(9700, 10200),
  c(10200, 10700),
  c(10700, 11200),
  c(11200, 11700)
)

get_range_index <- function(x, ranges) {
  idx <- which(sapply(ranges, function(r) x >= r[1] & x < r[2]))
  if (length(idx) == 0) return(NA)
  idx
}

# Example:
get_range_index(12000, ranges) # out of range
get_range_index(3200, ranges)

# Set up parallel processing
detectCores()

### PLEASE ENSURE THE CLUSTER IS SUITABLE FOR YOUR MACHINE!!!! ###
cl <- makeCluster(20)
registerDoParallel(cl)

sample.revealed <- foreach(i = 1:nrow(sample.out), .combine = rbind) %dopar% {
  row.target <- sample.out[i,]
  
  row.target$ET <- NA
  row.target$ST <- NA
  row.target$OL <- NA
  
  row_TW <- get_range_index(row.target$AgeBPcal, ranges)
  
  if(is.na(row_TW)){
    return(row.target)
  } else {
    row.reveal <- terra::extract(terra::vect(reveals_grid), y = data.frame(x = row.target$Lon, y = row.target$Lat))
    
    if(!is.na(row.reveal$LCGRID_ID[1])){
      reveals_results_st1 <- read.csv(paste(reveals.datalocation, "TW", row_TW, ".RVestimates.csv", sep = ""))
      
      reveal.st1.row <- reveals_results_st1[which(reveals_results_st1$LCGRID_ID == row.reveal$LCGRID_ID[1]),]
      
      row.target$ET <- reveal.st1.row$ET
      row.target$ST <- reveal.st1.row$ST
      row.target$OL <- reveal.st1.row$OL
    }
    
    return(row.target)
  }
}


stopCluster(cl)

# Repeat for Kern

# Set up parallel processing
detectCores()

### PLEASE ENSURE THE CLUSTER IS SUITABLE FOR YOUR MACHINE!!!! ###
cl <- makeCluster(20)
registerDoParallel(cl)

sample.revealed.kern <- foreach(i = 1:nrow(sample.revealed), .combine = rbind) %dopar% {
  row.target <- sample.revealed[i,]
  
  if(!is.na(row.target$OL)){
    return(row.target)
  } else {
    
    check.kern <- reveals_kern[which(reveals_kern$age..yrs.cal.BP. >= (row.target$AgeBPcal - 500)),]
    check.kern <- check.kern[which(check.kern$age..yrs.cal.BP. <= (row.target$AgeBPcal + 500)),]
    
    if(nrow(check.kern) > 0){
      
      check.kern <- check.kern[which(check.kern$lat <= (row.target$Lat + 0.5)),]
      check.kern <- check.kern[which(check.kern$lat >= (row.target$Lat - 0.5)),]
      check.kern <- check.kern[which(check.kern$long <= (row.target$Lon + 0.5)),]
      check.kern <- check.kern[which(check.kern$long >= (row.target$Lon - 0.5)),]
      
      if(nrow(check.kern) > 0) {
        
        row.target$OL <- check.kern$Open.land....[1]
        
        return(row.target)
      } else {
        return(row.target)
      }
      
    } else {
      return(row.target)
    }
    
  }
  
  
}

# Save file ----
write.csv(sample.out, paste("Outputs/SampleData_withvariables", Sys.Date(), ".csv"), row.names = F)

write.csv(sample.revealed.kern, paste("Outputs/SampleData_withreveals", Sys.Date(), ".csv"), row.names = F)
