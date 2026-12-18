# COST Action Short-Term Scientific Mission at ECMWF
# JUNE 2026
# l.paredes-fortuny@meteo.ub.edu
##############################################################
rm(list=ls())
gc()
##############################################################
# PATH
##############################################################

plotsfolder <- '/home/ecmv7171/new/plots/HW_exp/'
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
ireg <- 'WMED'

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
##############################################################
# MAIN
##############################################################
fclim <- paste0(datafolder, 'ERA5_new/t2m_ERA5toexp_12h_June_to_August_1981-2010_WMED.nc')
ncin_clim <- nc_open(fclim)
t2m_clim <- ncvar_get(ncin_clim, 't2m')
P95 <- apply(t2m_clim, c(1,2), 'quantile', 0.95, na.rm = T) - 273.15
nc_close(ncin_clim)


Lexpid <- list('iwqk'='exp', 'iwsq'='control')

fmask <- paste0(datafolder, 'land-sea_mask_exp_WMED.nc')
ncin_mask <- nc_open(fmask)
mask <- ncvar_get(ncin_mask, 'var172')
for(iexp in c('iwqk', 'iwsq')){
    print(iexp)
    ft2m <- paste0(datafolder, 'ensmean/t2m_SM_',iexp,'_2025-06-12_to_2025-08-22_12_ensmean_WMED.nc')
    ncin <- nc_open(ft2m)
    t2m <- ncvar_get(ncin, 'var167') - 273.15
    nc_close(ncin)

    ft00 <- paste0(datafolder, 'ensmean/t2m_SM_',iexp,'_2025-06-12_to_2025-08-22_00_ensmean_WMED.nc')
    ncin <- nc_open(ft00)
    t00 <- ncvar_get(ncin, 'var167') - 273.15
    nc_close(ncin)

    HWD <- array(0, dim = dim(t2m))

    for (tt in 1:ntt){
        aux <- array(0, dim = c(nlon, nlat))
        aux[t2m[,,tt] > P95] <- 1
        HWD[,,tt] <- aux
    }



    HWD <- three_consecutive_days(X = HWD)

    # ### si la separació entre 2 AHWs és 1 dia, també és AHW
    for (ii in 1:nlon) {
        for (jj in 1:nlat) {
        ts_HWD <- HWD[ii,jj,]
        if (sum(ts_HWD)>3) {
            for (j in which(ts_HWD == 1)[-c(length(which(ts_HWD == 1)), length(which(ts_HWD == 1))-1)]) {
            if(ts_HWD[j+2] == 1){
                ts_HWD[j+1] <- 1}
            }
            HWD[ii,jj,] <- ts_HWD
        }
        }
    }
    HWD[mask < 0.5] <- 0


    intensity <- array(0, dim = dim(t2m)) 
    for(tt in 1:ntt){
        aux <- t2m[,,tt] - P95
        aux[aux <= 0] <- NA
        aux[HWD[,,tt] == 0] <- NA

        intensity[,,tt] <- aux
    }


    ##############################################
    ### EXPORT NETCDF
    ncin <- nc_open(filename = ft2m)

    # Recreate dimensions from source file
    dim_lat<-ncdim_def('lat', 'degrees', lat,
                        create_dimvar=TRUE, longname='latitude')
    dim_lon<-ncdim_def('lon', 'degrees', lon, 
                        create_dimvar=TRUE, longname='longitude')
    dim_time <- ncdim_def('time', 'days', 1:dim(HWD)[3],
                        unlim = TRUE)

    # Create new variable

    Lnewvars <- list('HWD'=HWD, 'intensity'=intensity, 't2m'=t2m, 't00'=t00)

    ###############################
    mv <- NA # missing value
    
    var_HW <- ncvar_def('HWD', 'dimensionless', list(dim_lon, dim_lat, dim_time), 
                        longname = 'HWD', mv)
    var_int <- ncvar_def('intensity', 'dimensionless', list(dim_lon, dim_lat, dim_time), 
                        longname = 'intensity', mv)
    var_t2m <- ncvar_def('t2m', 'dimensionless', list(dim_lon, dim_lat, dim_time), 
                        longname = 't2m', mv)
    var_t00 <- ncvar_def('t00', 'dimensionless', list(dim_lon, dim_lat, dim_time), 
                        longname = 't00', mv)
    ## NEW NC
    fout <- paste0('/perm/ecmv7171/data/new/newHWD_',iexp,'_WMED.nc')
    ncnew <- nc_create(fout,
                        list(var_HW, var_int, var_t2m, var_t00), 
                        force_v4=TRUE)

    # Write data
    ncvar_put(ncnew, var_HW, HWD, verbose=FALSE)
    ncvar_put(ncnew, var_int, intensity, verbose=FALSE)
    ncvar_put(ncnew, var_t2m, t2m, verbose=FALSE)
    ncvar_put(ncnew, var_t00, t00, verbose=FALSE)


    # Close files
    nc_close(ncnew)
    nc_close(ncin)
}


