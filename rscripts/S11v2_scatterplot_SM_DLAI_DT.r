# COST Action Short-Term Scientific Mission at ECMWF
# JUNE 2026
# l.paredes-fortuny@meteo.ub.edu
# Compared to S11, here We exchange SM by DLAI
##############################################################
rm(list=ls())
gc()
##############################################################
# PATH
##############################################################
SCRIPT <- 'S11v2'
plotsfolder <- '/home/ecmv7171/october/plots/DT_SM/'
datafolder <- '/perm/ecmv7171/data/new/'

##############################################################
# LOAD LIBRARIES
##############################################################
library('ncdf4') # open nc files
library('ggplot2') # ploting
library('ggpubr')
library('reshape2')
source('/home/ecmv7171/new/rscripts/lib_STSM.R')


##############################################################
# PARAMETERS
##############################################################

# aa <- '/perm/ecmv7171/data/new/DF_october/S08_DF_DT_ensmean_IP_00.csv'
# bb <- read.table(aa, header = T)
##############################################################
# VARIABLE INITIALIZATION 
##############################################################

vtarget_dates <- as.character(format.Date(seq.Date(from = as.Date('2025-06-12'), 
                  to = as.Date('2025-08-22'), by = 'days'), '%Y-%m-%d'))
vmonth <- as.integer(format.Date(vtarget_dates, '%m'))

ntt <- length(vtarget_dates)


########################################################
# MAIN 
########################################################
library(dplyr)
vbins_SM <- c(-4,-2,0) # Now they are DLAI bins
for (ireg in c('IP', 'CWE', 'CE', 'NWE')){

    kk <- 1
    Lplots <- list()
    for (th in c('00', '12')){
        print(c(ireg, th))
        fin <-  paste0(datafolder, 'DF_october/S08_DF_DT_ensmean_',ireg,'_',th,'.csv')
        dplot <- read.table(fin, header = T)

        dplot$date <- as.Date(dplot$date, "%Y-%m-%d")

       ## Stratified by control SM
        dplot$SM_bin <- 0
        for (ism in 1:length(vbins_SM)){

            if (ism == length(vbins_SM)){
                dplot$SM_bin[dplot$DLAI >= vbins_SM[ism]] <- ism
            }else{
                dplot$SM_bin[(dplot$DLAI >= vbins_SM[ism])&(dplot$DLAI < vbins_SM[ism+1])] <- ism

            }
        }
        str_ism <- c(paste0('[',vbins_SM[1], ', ', vbins_SM[2],')'), paste0('[',vbins_SM[2], ', ', vbins_SM[3],')'), paste0('≥',vbins_SM[3]))

        for (ism in 1:length(vbins_SM)){

            dSM <- filter(dplot, SM_bin == ism)
            grafic <- ggplot() + 
                    geom_point(aes(x=SM_control, y =Dt2m, color = DLAI), data = dSM) + 
                    ggtitle(paste0(th, ' SM ', str_ism[ism])) + 
                    scale_y_continuous(limits = c(-3,3)) + theme_bw()
            Lplots[[kk]] <- grafic
            kk <- kk + 1
        }

        
    }
    nom <- paste0(plotsfolder, SCRIPT,'_scatterplot_DT_SM_DLAI_',ireg,'.jpeg')


    multiplot <- ggarrange(plotlist = Lplots,ncol =3,nrow = 2,legend='bottom', common.legend = T) + 
            theme(plot.margin = unit(c(1,1,1,1), unit = "cm"))
    jpeg(filename = nom, width = 3000, height = 2300)
    print(annotate_figure(multiplot, top = text_grob(paste0(ireg), 
                                                color = "black",
                                                face = "plain",   
                                                size = 35, vjust = 1)))
    dev.off()
}
        
