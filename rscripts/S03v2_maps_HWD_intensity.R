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

Lexpid <- list('iwsq'='control',  'iwqk' = 'exp' )

##############################################################
# MAIN
##############################################################
Ltitols <- c('intensity'='HW intensity')
Lunitats <- c('intensity'='°C')
LX <- list()
for(iexp in c('iwqk', 'iwsq')){
    fHWD <- paste0(datafolder, 'HWD_',iexp,'_WMED.nc')
    ncin <- nc_open(fHWD)

    HWD <- ncvar_get(ncin, 'HWD')


    aux <- ncvar_get(ncin, 'intensity')
    aux[HWD == 0] <- 0
    LX[[Lexpid[[iexp]]]] <- aux
   
    nc_close(ncin)
}



vera5_dates <- as.character(format.Date(seq.Date(from = as.Date('2025-06-01'), 
                  to = as.Date('2025-08-31'), by = 'days'), '%Y-%m-%d'))
tt1 <- which(vera5_dates == vtarget_dates[1])
tt2 <- which(vera5_dates == rev(vtarget_dates)[1])

fHWD <- paste0(datafolder, 'HWD_ERA5_WMED.nc')
ncin <- nc_open(fHWD)

HWD <- ncvar_get(nc = ncin, varid = 'HWD', start = c(1,1,tt1), count = c(-1, -1, length(tt1:tt2)))
lat_era5 <- ncvar_get(nc = ncin, varid = 'lat')
lon_era5 <- ncvar_get(nc = ncin, varid = 'lon')



aux <- ncvar_get(nc = ncin, varid = 'intensity', start = c(1,1,tt1), count = c(-1, -1, length(tt1:tt2)))
aux[HWD == 0] <- 0
LX[['ERA5']] <- aux

nc_close(ncin)

fmask <- paste0(datafolder, 'land-sea_mask_exp_WMED_regions.nc')
ncin <- nc_open(filename = fmask)
Lmask <- list()
for (ireg in c('IP', 'CWE', 'NWE', 'CE')){
    Lmask[[ireg]] <- ncvar_get(ncin, varid = ireg)
}

for(tt in 1:ntt){
    print(tt)

    aux1 <- range(LX[['control']][,,tt], na.rm = T)
    aux2 <- range(LX[['exp']][,,tt], na.rm = T)
    aux3 <- range(LX[['ERA5']][,,tt], na.rm = T)

    titol <- vtarget_dates[tt]
    Lplots <- list()
    kk <- 1
    for(iexp in c('control', 'exp')){
        Lplots[[kk]] <- get_map_X_reggrid(nom = '',
                        X = LX[[iexp]][,,tt], 
                        lon = lon2, 
                        lat = lat,
                        titol= paste0(iexp),
                        subtitol = NULL, 
                        redblue = F,
                        breaks = waiver(), 
                        limits = range(aux1, aux2, aux3), 
                   
                        titol_llegenda='°C', 
                        legend.position = 'bottom', legend.direction = 'horizontal',
                        legend.key.width = 2, legend.key.height = 1,
                        plot.width=2000, plot.height=1000,
                        size.text=30, size.title=35, 
                        print.plot = F, return.plot = T,
                        breaks_color = NULL, 
                        plot.margin = rep(0.75, 4))
        kk <- kk + 1

    }

    grafic <- get_map_X_reggrid(nom = '',
                    X = LX[['exp']][,,tt]-LX[['control']][,,tt], 
                    lon = lon2, 
                    lat = lat,
                    titol= paste0('Experiment - control'),
                    subtitol = NULL, 
                    redblue = T,
                    breaks = waiver(), 
                    limits = c(-3.5,3.5), 
                    titol_llegenda='°C', 
                    legend.position = 'bottom', legend.direction = 'horizontal',
                    legend.key.width = 2, legend.key.height = 1,
                    plot.width=2000, plot.height=1000,
                    size.text=30, size.title=35, 
                    print.plot = F, return.plot = T,
                    breaks_color = NULL, 
                    plot.margin = rep(0.75, 4))


    Llabel <- list()
    for (ireg in c('IP', 'CWE', 'NWE', 'CE')){
        DT_ireg <- LX[['exp']][,,tt]-LX[['control']][,,tt]
        DTavg_ireg <- apply(X = DT_ireg, MARGIN = c(1,2), FUN = 'mean', na.rm = T)
        DTavg_ireg[Lmask[[ireg]] < 0.5] <- NA
        raux <- round(range(DTavg_ireg, na.rm = T),2)
        maux <- round(mean(DTavg_ireg, na.rm = T),2)
        Llabel[[ireg]] <- paste0(maux)
        # Llabel[[ireg]] <- paste0(maux,' [',   raux[1], ', ', raux[2],']')
    }

    Lplots[[kk]] <- grafic + 
                        annotate("rect", xmin = -10, xmax = 4, ymin = 36.03, ymax = 43.9, fill = NA, colour = 'blue', size = 2) + 
                        annotate("rect", xmin = -5.3, xmax = 8.4, ymin = 42.2, ymax = 51, fill = NA, colour = 'blue', size = 2) + 
                        annotate("rect", xmin = 4.5, xmax = 15.5, ymin = 45, ymax = 55, fill = NA, colour = 'blue', size = 2) + 
                        annotate("rect", xmin = -10, xmax = 2, ymin = 49, ymax = 59, fill = NA, colour = 'blue', size = 2)+
                        annotate("label", x = 0, y = 39, label = Llabel[['IP']], size = 15) + 
                        annotate("label", x = -7, y = 58, label = Llabel[['NWE']], size = 15) +
                        annotate("label", x = 7, y = 55, label = Llabel[['CE']], size = 15) + 
                        annotate("label", x = -7, y = 47, label = Llabel[['CWE']], size = 15) 


    kk <- kk + 1

    Lplots[[kk]] <- get_map_X_reggrid(nom = '',
                        X = LX[['ERA5']][,,tt], 
                        lon = lon_era5, 
                        lat = lat_era5,
                        titol= 'ERA5',
                        subtitol = NULL, 
                        redblue = F,
                        breaks = waiver(), 
                        limits = range(aux1, aux2, aux3), 
                        titol_llegenda='°C', 
                        legend.position = 'bottom', legend.direction = 'horizontal',
                        legend.key.width = 2, legend.key.height = 1,
                        plot.width=2000, plot.height=1000,
                        size.text=30, size.title=35, 
                        print.plot = F, return.plot = T,
                        breaks_color = NULL, 
                        plot.margin = rep(0.75, 4))

    nom <- paste0(plotsfolder,SCRIPT ,'_HWD_intensity_',vtarget_dates[tt],'_WMED.jpeg')
    multiplot <- ggarrange(plotlist = Lplots,ncol =2,nrow = 2,legend='bottom', common.legend = F) + 
                    theme(plot.margin = unit(c(1,1,1,1), unit = "cm"))
    jpeg(filename = nom, width = 2500, height = 2000)
    print(annotate_figure(multiplot, top = text_grob(paste0(vtarget_dates[tt], ' (',SCRIPT,')'), 
                                                color = "black",
                                                face = "plain",   
                                                size = 35, vjust = 1)))
    dev.off()                

}
   