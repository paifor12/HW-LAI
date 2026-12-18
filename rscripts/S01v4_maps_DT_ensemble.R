# COST Action Short-Term Scientific Mission at ECMWF
# JUNE 2026
# l.paredes-fortuny@meteo.ub.edu
##############################################################
# Updates: 
# - Weekly mean difference instead of monthly mean of previous version
# - Also produces maps of relative change (percentage) instead of absolute temperature
# - Add script code in the title
##############################################################
rm(list=ls())
gc()
##############################################################
# PATH
##############################################################

plotsfolder <- '/home/ecmv7171/october/plots/DT/'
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
SCRIPT <- 'S01v4'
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

##############################################################
# MAIN
##############################################################
# PREPARE LAI DATA
vmonths <- as.integer(format.Date(vtarget_dates, "%m"))

fexp <- paste0(datafolder,'LAI_iwqk_month_hveg_WMED.nc')
ncexp <- nc_open(fexp)
LAI_exp <- ncvar_get(ncexp, 'lai_hv') 
nc_close(ncexp)

fctl <- paste0(datafolder,'LAI_iwsq_month_hveg_WMED.nc')
ncctl <- nc_open(fctl)
LAI_ctl <- ncvar_get(ncctl, 'lai_hv') 
nc_close(ncctl)

DLAI <- LAI_exp - LAI_ctl

for (th in c('00', '12')){


    fexp <- paste0(datafolder,'ensmean/t2m_SM_iwqk_2025-06-12_to_2025-08-22_',th,'_ensmean_WMED.nc')
    ncexp <- nc_open(fexp)
    t2m_exp <- ncvar_get(ncexp, 'var167') 
    nc_close(ncexp)

    fctl <- paste0(datafolder,'ensmean/t2m_SM_iwsq_2025-06-12_to_2025-08-22_',th,'_ensmean_WMED.nc')
    ncctl <- nc_open(fctl)
    t2m_ctl <- ncvar_get(ncctl, 'var167') 
    nc_close(ncctl)

    DT <- t2m_exp - t2m_ctl

    DT[mask_WMED < 0.5] <- NA

    vlim <- c(-1,1)
    # vlim <- c(0,0)
    # ### Get limits for plotting
    # tt <- 1
    # for(idx in 1:10){ 
     
    
    #     jj <- tt:(tt+6)
    #     tt <- tt + 7
    #     DT_tt <- apply(DT[,,jj], c(1,2), 'mean', na.rm = T)

    #     raux <- range(DT_tt, na.rm = T)
    #     vlim[1] <- ifelse(raux[1] < vlim[1], raux[1], vlim[1])
    #     vlim[2] <- ifelse(raux[2] > vlim[2], raux[2], vlim[2])

    #     print(c('Calculant limits... ', idx))
    # }



    Lplots <- list()
    kk <- 1
    tt <- 1
    for(idx in 1:10){ 
     
    
        jj <- tt:(tt+6)
        tt <- tt + 7
        DT_tt <- apply(DT[,,jj], c(1,2), 'mean', na.rm = T)
        d1 <- format.Date(vtarget_dates[jj[1]], '%d %b')
        d2 <- format.Date(vtarget_dates[rev(jj)[1]], '%d %b')

        raux <- round(range(DT_tt, na.rm = T),2)
        maux <- round(mean(DT_tt, na.rm = T),2)
        print(c(th, idx, raux))

        titol <- paste0(d1, ' to ', d2,' ',maux,' [',   raux[1], ', ', raux[2],']')


        grafic <- get_map_X_reggrid(nom = '',
                        X = DT_tt, 
                        lon = lon2, 
                        lat = lat,
                        titol= titol,
                        subtitol = NULL, 
                        redblue = T,
                        breaks = waiver(), 
                        limits = vlim, 
                        titol_llegenda='Difference\n(°C)', 
                        legend.position = 'bottom', legend.direction = 'horizontal',
                        legend.key.width = 2, legend.key.height = 1,
                        plot.width=2000, plot.height=1000,
                        size.text=30, size.title=35, 
                        print.plot = F, return.plot = T,
                        breaks_color = NULL, 
                        plot.margin = rep(0.75, 4))


        Llabel <- list()
        fmask <- paste0(datafolder, 'land-sea_mask_exp_WMED_regions.nc')
        ncin <- nc_open(filename = fmask)
        for (ireg in c('IP', 'CWE', 'NWE', 'CE')){

            mask <- ncvar_get(nc = ncin, varid = ireg)

            DT_ireg <- DT_tt

            DT_ireg[mask < 0.5] <- NA

            DTavg_ireg <- apply(X = DT_ireg, MARGIN = c(1,2), FUN = 'mean')

            raux <- round(range(DTavg_ireg, na.rm = T),2)
            maux <- round(mean(DTavg_ireg, na.rm = T),2)
            Llabel[[ireg]] <- maux#paste0(maux,' [',   raux[1], ', ', raux[2],']')
        }
        nc_close(ncin)
        Lplots[[kk]] <- grafic + 
                            annotate("rect", xmin = -10, xmax = 4, ymin = 37, ymax = 44, fill = NA, colour = 'blue', size = 2) + 
                            annotate("rect", xmin = -5.5, xmax = 8.5, ymin = 42, ymax = 51, fill = NA, colour = 'blue', size = 2) + 
                            annotate("rect", xmin = 4.5, xmax = 15.5, ymin = 45, ymax = 55, fill = NA, colour = 'blue', size = 2) + 
                            annotate("rect", xmin = -10, xmax = 2, ymin = 49, ymax = 59, fill = NA, colour = 'blue', size = 2)+
                            annotate("label", x = 2, y = 39, label = Llabel[['IP']], size = 15) + 
                            annotate("label", x = -10, y = 57, label = Llabel[['NWE']], size = 15) +
                            annotate("label", x = 10, y = 55, label = Llabel[['CE']], size = 15) + 
                            annotate("label", x = -5, y = 47, label = Llabel[['CWE']], size = 15) 

        kk <- kk + 1
    }


    nom <- paste0(plotsfolder, SCRIPT,'_map_mean_DT_per_month_',th,'_June-Aug_2025_WMED.jpeg')
    multiplot <- ggarrange(plotlist = Lplots,ncol =4,nrow = 3,legend='bottom', common.legend = T) + 
                    theme(plot.margin = unit(c(1,1,1,1), unit = "cm"))
    jpeg(filename = nom, width = 3000, height = 2300)
    print(annotate_figure(multiplot, top = text_grob(paste0('t2m at ',th,'h mean difference (',SCRIPT,')'), 
                                                color = "black",
                                                face = "plain",   
                                                size = 35, vjust = 1)))
    dev.off()
}
