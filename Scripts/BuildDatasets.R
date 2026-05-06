# Information ----
## Author: M R Kerr
## Last edit: 18-10-2025 12:00
## Summary: This code builds the datasets used for extracting variables associated with dated isotope samples
## Datasets are public, and can be downloaded from the links and references inclu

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

### Load in human population data:
# HYDE 3.2
hyde.pop <- stack(list.files("Data/HYDE/dpop/", full.names = T, pattern = "popd", recursive = T))
#hyde.pop <- raster(list.files("O://Nat_Ecoinformatics-tmp/MatthewKerr_au738027/2016_beta_release", full.names = T, pattern = "popc", recursive = T))

# Ordenez and Riede
AlFe.pop <- readRDS("Data/Ordonez and Riede/50Percent/PaleoPopDenEst50.RData")

AlFe.pop <- unlist(lapply(AlFe.pop, function(x){
  y <- stack(x)
  y <- mean(y, na.rm = T)
  return(y)
}))
AlFe.pop <- stack(AlFe.pop)

### Load in climate data:
## Temperature:
bio01 <- stack(list.files("Data/CHELSA_TRACE/", 
                          pattern = "bio01", full.names = T))
bio04 <- stack(list.files("Data/CHELSA_TRACE/", 
                          pattern = "bio04", full.names = T))
bio05 <- stack(list.files("Data/CHELSA_TRACE/", 
                          pattern = "bio05", full.names = T))
bio06 <- stack(list.files("Data/CHELSA_TRACE/", 
                          pattern = "bio06", full.names = T))

## Precipitation:
bio12 <- stack(list.files("Data/CHELSA_TRACE/", 
                          pattern = "bio12", full.names = T))
bio13 <- stack(list.files("Data/CHELSA_TRACE/", 
                          pattern = "bio13", full.names = T))
bio14 <- stack(list.files("Data/CHELSA_TRACE/", 
                          pattern = "bio14", full.names = T))
bio15 <- stack(list.files("Data/CHELSA_TRACE/", 
                          pattern = "bio15", full.names = T))


### Load in elevation data:
elevation <- stack(list.files("Data/CHELSA-TraCE21k/DEM/", 
                              pattern = "dem", full.names = T))

## Get and standardise the year values ----

# Functions to process each element
process_Hyde <- function(value) {
  if (grepl("AD", value)) {
    numeric_portion <- as.numeric(gsub("popd_(\\d+)AD", "\\1", value))
    result <- numeric_portion - 2000
  } else {
    numeric_portion <- as.numeric(gsub("popd_(\\d+)BC", "\\1", value))
    result <- -1 * (numeric_portion + 2000)
  }
  return(result)
}

process_AlFe <- function(value){
  x <- strsplit(value, "P.")[[1]][2]
  x <- as.numeric(x) * 10 * -1
  return(x)
}

process_chelsa <- function(value){
  x <- strsplit(value, "_")[[1]][4]
  x <- sub('.', '-', x, fixed = TRUE)
  x <- as.numeric(x) * 100
  x <- x - 2000
  return(x)
}

# Standardise names
HydeNames <- sapply(names(hyde.pop), process_Hyde)
AlFeNames <- sapply(names(AlFe.pop), process_AlFe)
CHELSANames <- as.numeric(sapply(names(bio01), process_chelsa))

# Create layer file
extract.layers <- list(
  hyde.potential = hyde.pop,
  alfe.potential = AlFe.pop,
  bio01.potential = bio01,
  bio04.potential = bio04,
  bio05.potential = bio05,
  bio06.potential = bio06,
  bio12.potential = bio12,
  bio13.potential = bio13,
  bio14.potential = bio14,
  bio15.potential = bio15,
  elevation.potential = elevation
)

# Save for other code ----
saveRDS(extract.layers, file = "Data/Variables_stack.RDS")
saveRDS(list(AlFeNames, HydeNames, CHELSANames), file = "Data/Names_list.RDS")
