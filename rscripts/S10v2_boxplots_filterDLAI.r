# COST Action Short-Term Scientific Mission at ECMWF
# JUNE 2026
# l.paredes-fortuny@meteo.ub.edu
##############################################################
rm(list=ls())
gc()
##############################################################
# PATH
##############################################################
SCRIPT <- 'S10v3'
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
vbins_SM <- c(0,0.1,0.3)
for (ireg in c('IP', 'CWE', 'CE', 'NWE')){



    for (th in c('00', '12')){
        print(c(ireg, th))
        fin <-  paste0(datafolder, 'DF_october/S08_DF_DT_ensmean_',ireg,'_',th,'.csv')
        dplot <- read.table(fin, header = T)
        dplot <- filter(dplot, DLAI < 0)
        dplot$date <- as.Date(dplot$date, "%Y-%m-%d")

        ## Stratified by control SM
        dplot$SM_bin <- 0
        for (ism in 1:length(vbins_SM)){

            if (ism == length(vbins_SM)){
                dplot$SM_bin[dplot$SM_control >= vbins_SM[ism]] <- ism
            }else{
                dplot$SM_bin[(dplot$SM_control >= vbins_SM[ism])&(dplot$SM_control < vbins_SM[ism+1])] <- ism

            }
        }

        dstat <- get_dstat(din = dplot, col_group = SM_bin, col_X = Dt2m)
        dstat$SM_bin[dstat$SM_bin == 1] <- paste0('[',vbins_SM[1], ', ', vbins_SM[2],')')
        dstat$SM_bin[dstat$SM_bin == 2] <- paste0('[',vbins_SM[2], ', ', vbins_SM[3],')')
        dstat$SM_bin[dstat$SM_bin == 3] <- paste0('≥',vbins_SM[3])

        titol_mean <- paste0('Mean Δt2m: ',round(mean(dstat$mean, na.rm = T),2), '°C. DLAI >=0')
        grafic <- print_boxplot(dstat = dstat, 
                                alpha = 1,
                                col_group = SM_bin, 
                                col_fill = perc_pos, 
                                #limy = ylim_DT,
                                titolx = 'SM', 
                                titoly = paste0('Δt2m ',th,'h (°C)'), 
                                titol = paste0('(',SCRIPT, ') ',ireg, ' t2m at ',th,'h ', titol_mean), #Ltitol_HW[[ihw]], #paste0('HW = ', ihw, ' ', titol_SM), 
                                titol_fill = 'Percentage \nof positive \nΔt2m\n  ', 
                                limits_fill = c(0,100), 
                                midpoint = 50,
                                redblue = T, 
                                size.text = 30,
                                size.title = 30,                                             
                                legend.key.height = 5,
                                legend.key.width = 3)



        
        nom <- paste0(plotsfolder, SCRIPT,'boxplot_DT_SM_',ireg,'_at_',th,'h.jpeg')

        jpeg(filename = nom, width = 1000, height = 1500)
            print(grafic)
        dev.off()
    }
}
        
