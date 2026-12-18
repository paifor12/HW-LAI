# COST Action Short-Term Scientific Mission at ECMWF
# JUNE 2026
# l.paredes-fortuny@meteo.ub.edu
##############################################################
rm(list=ls())
gc()
##############################################################
# PATH
##############################################################
SCRIPT <- 'S08'
plotsfolder <- '/home/ecmv7171/october/plots/DT_SM/'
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


##############################################################
# VARIABLE INITIALIZATION 
##############################################################

vtarget_dates <- as.character(format.Date(seq.Date(from = as.Date('2025-06-12'), 
                  to = as.Date('2025-08-22'), by = 'days'), '%Y-%m-%d'))
vmonth <- as.integer(format.Date(vtarget_dates, '%m'))

ntt <- length(vtarget_dates)
# MASK
fmask <- paste0(datafolder, 'land-sea_mask_exp_WMED.nc')
ncin <- nc_open(filename = fmask)
aux_mask <- ncvar_get(nc = ncin, varid = 'var172')
mask_WMED <- array(0, dim = dim(aux_mask))
mask_WMED[aux_mask > 0.5] <- 1
nc_close(ncin)

fmask <- paste0(datafolder, 'land-sea_mask_exp_WMED_regions.nc')
ncin <- nc_open(filename = fmask)
Lmask <- list()
for (ireg in c('IP', 'CWE', 'CE', 'NWE')){
    Lmask[[ireg]] <- ncvar_get(nc = ncin, varid = ireg)
}
nc_close(ncin)
##############################################################
# MAIN
##############################################################


Lexpid <- list('iwsq'='control',  'iwqk' = 'exp' )
for (ireg in c('IP', 'CWE', 'CE', 'NWE')){

    mask <- Lmask[[ireg]]

    ## LOAD DATA
    for (th in c('00', '12')){

        Ldout <- list()
        LX <- list()
        for (iexp in c('iwqk', 'iwsq')){ 
            fin <- paste0(datafolder,'ensmean/t2m_SM_',iexp,'_2025-06-12_to_2025-08-22_',th,'_ensmean_WMED.nc')
            ncin <- nc_open(fin)

            lat <- ncvar_get(ncin, 'lat')
            lon <- ncvar_get(ncin, 'lon')
            lon2 <- lon
            lon2[which(lon >= 180)] <- lon[lon >= 180] - 360
            nlat <- length(lat)
            nlon <- length(lon)
            t2m <- ncvar_get(ncin, 'var167') - 273.15
            t2m[mask_WMED == 0] <- NA
            t2m[mask == 0] <- NA
            LX[[paste0('t2m_', Lexpid[[iexp]])]] <- t2m

            SM <- ncvar_get(ncin, 'var40')
            SM[mask_WMED == 0] <- NA
            SM[mask == 0] <- NA
            LX[[paste0('SM_', Lexpid[[iexp]])]] <- SM

            nc_close(ncin)

            fLAI <- paste0('/perm/ecmv7171/data/new/LAI_',iexp,'_month_hveg_WMED.nc')
            ncin <- nc_open(fLAI)
            LAI_months <- ncvar_get(ncin, varid = 'lai_hv')

            LAI <- array(NA, dim = dim(SM))
            vmonths <- as.numeric(format.Date(vtarget_dates, '%m'))
            for (tt in 1:ntt){
                LAI[,,tt] <- LAI_months[,,vmonths[tt]]
            }
            LX[[paste0('LAI_', Lexpid[[iexp]])]] <- LAI

        }

        LX[['Dt2m']] <- LX[['t2m_exp']] - LX[['t2m_control']]   
        LX[['DSM']] <- LX[['SM_exp']] - LX[['SM_control']]     
        LX[['DLAI']] <- LX[['LAI_exp']] - LX[['LAI_control']]     

        kk <- 1
        for(tt in 1:length(vtarget_dates)){
            print(c(ireg, th, tt))
            for (ii in 1:nlon){
                for (jj in 1:nlat){
                    if(mask[ii,jj]== 1){
                        if(!is.na(t2m[ii,jj,1])){
 
                            Laux <- list('region'=ireg,
                                        'ii'=ii,
                                        'jj'=jj,
                                        'lat'=lat[jj], 
                                        'lon'= lon2[ii], 
                                        'date'=vtarget_dates[tt], 
                                        'th'=th)
                            for(ivar in names(LX)){
                                Laux[[ivar]] <- LX[[ivar]][ii,jj,tt]
                            }
                            Ldout[[kk]] <- Laux
                            kk <-kk + 1
                        }
                    }
                }
            }
        }
        dout <- do.call(rbind.data.frame, Ldout)

        write.table(dout, file = paste0(datafolder, 'DF_october/', SCRIPT,'_DF_DT_ensmean_',ireg,'_',th,'.csv'),  row.names = F)

    }

}


