# COST Action Short-Term Scientific Mission at ECMWF
# JUNE 2026
# l.paredes-fortuny@meteo.ub.edu
##############################################################
# Updates:
# - Afegim requadre amb mitjana per regió
##############################################################
rm(list=ls())
gc()
##############################################################
# PATH
##############################################################

plotsfolder <- '/home/ecmv7171/october/plots/HW/'
datafolder <- '/perm/ecmv7171/data/new/'

##############################################################
# LOAD LIBRARIES
##############################################################
library('ncdf4') # open nc files
library('ggplot2') # ploting
library('ggpubr')
source('/home/ecmv7171/new/rscripts/lib_STSM.R')


##############################################################
# PARAMETERS
##############################################################
SCRIPT <- 'S03v2'

##############################################################
# VARIABLE INITIALIZATION 
##############################################################

vtarget_dates <- as.character(format.Date(seq.Date(from = as.Date('2025-06-12'), 
                  to = as.Date('2025-08-22'), by = 'days'), '%Y-%m-%d'))

# MASK
fmask <- paste0(datafolder, 'land-sea_mask_exp_WMED.nc')
ncin <- nc_open(filename = fmask)
mask_WMED <- ncvar_get(nc = ncin, varid = 'var172')

lat <- ncvar_get(nc = ncin, varid = 'lat')
lon <- ncvar_get(nc = ncin, varid = 'lon')
# TRANSFORM LON
lon2 <- lon
lon2[which(lon >= 180)] <- lon[lon >= 180] - 360
nlon <- length(lon)
nlat <- length(lat)
ntt <- length(vtarget_dates)
nc_close(ncin)
##############################################################
# MAIN
##############################################################

Llat <- list('IP' = c(36.03, 43.9), 
             'CWE' = c(42.2, 51),
             'NWE'= c(50, 59), 
             'CE' = c(45,55))
Llon <- list('IP' = c(-10, 4.2), 
             'CWE' = c(-5.3, 8.4),
             'NWE'= c(-10,2), 
             'CE' = c(4.5,15.5))
Lmask <- list('WMED'=mask_WMED)

for (ireg in c('IP', 'CWE', 'NWE', 'CE')){

    new_mask <- array(1, dim(mask_WMED))
    new_mask[which((lon < Llon[[ireg]][1])|(lon > Llon[[ireg]][2])),] <- 0

    new_mask[,which((lat < Llat[[ireg]][1])|(lat > Llat[[ireg]][2]))] <- 0

    Lmask[[ireg]] <- new_mask
}

  
##############################################
### EXPORT NETCDF

# Recreate dimensions from source file
dim_lat<-ncdim_def('lat', 'degrees', lat,
                    create_dimvar=TRUE, longname='latitude')
dim_lon<-ncdim_def('lon', 'degrees', lon, 
                    create_dimvar=TRUE, longname='longitude')
dim_time <- ncdim_def('time', 'days', 1,
                    unlim = TRUE)

# Create new variable

Lnewvars <- Lmask

###############################
mv <- NA # missing value

var_mask1 <- ncvar_def('WMED', 'dimensionless', list(dim_lon, dim_lat, dim_time), 
                    longname = 'WMED', mv)
var_mask2 <- ncvar_def('IP', 'dimensionless', list(dim_lon, dim_lat, dim_time), 
                    longname = 'IP', mv)
var_mask3 <- ncvar_def('CWE', 'dimensionless', list(dim_lon, dim_lat, dim_time), 
                    longname = 'CWE', mv)
var_mask4 <- ncvar_def('NWE', 'dimensionless', list(dim_lon, dim_lat, dim_time), 
                    longname = 'NWE', mv)
var_mask5 <- ncvar_def('CE', 'dimensionless', list(dim_lon, dim_lat, dim_time), 
                    longname = 'CE', mv)



## NEW NC
fout <- paste0(datafolder, 'land-sea_mask_exp_WMED_regions.nc')
ncnew <- nc_create(fout,
                    list(var_mask1, var_mask2, var_mask3, var_mask4, var_mask5), 
                    force_v4=TRUE)

# Write data
ncvar_put(ncnew, var_mask1, Lmask[['WMED']], verbose=FALSE)
ncvar_put(ncnew, var_mask2, Lmask[['IP']], verbose=FALSE)
ncvar_put(ncnew, var_mask3, Lmask[['CWE']], verbose=FALSE)
ncvar_put(ncnew, var_mask4, Lmask[['NWE']], verbose=FALSE)
ncvar_put(ncnew, var_mask5, Lmask[['CE']], verbose=FALSE)



# Close files
nc_close(ncnew)
nc_close(ncin)


