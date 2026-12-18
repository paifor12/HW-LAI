# COST Action Short-Term Scientific Mission at ECMWF
# JUNE 2026
# l.paredes-fortuny@meteo.ub.edu
##############################################################
rm(list=ls())
gc()
##############################################################
# PATH
##############################################################
SCRIPT <- 'S09'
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


########################################################
# MAIN 
########################################################
library(dplyr)
vbins_SM <- c(0,0.1,0.3)
for (ireg in c('IP', 'CWE', 'CE', 'NWE')){

    for (th in c('00', '12')){
        print(c(ireg, th))
        fin <-  paste0(datafolder, 'DF_october/S08_DF_DT_ensmean_',ireg,'_',th,'.csv')
        dout <- read.table(fin, header = T)
        dout$date <- as.Date(dout$date, "%Y-%m-%d")

        ## Stratified by control SM
        Lplots <- list()
        kk <- 1
        for (ism in 1:length(vbins_SM)){
            dplot <- dout
            if (ism == length(vbins_SM)){
                titol <- paste0('SM ≥ ', vbins_SM[ism])
                dplot <- filter(dout, SM_control >= vbins_SM[ism])
            }else{
                titol <- paste0('SM in [', vbins_SM[ism], ', ', vbins_SM[ism+1],')')
                dplot <- filter(dplot, (SM_control >= vbins_SM[ism])&(SM_control < vbins_SM[ism+1]))
            }
            dstat <- get_dstat(din = dplot, col_group = date, col_X = Dt2m)

            # dstat <- filter(dstat, sd != 0)
            titol_mean <- paste0('Mean of daily mean Δt2m: ',round(mean(dstat$mean, na.rm = T),2), '°C')
            titol_perc <- paste0(round(100*sum(dstat$perc_pos > 50)/ntt) , ' % of days with most points with Δt2m > 0')
            grafic <- print_boxplot_xdates(dstat = dstat, alpha = 1,
                                            col_group = date, 
                                            col_fill = perc_pos,
                                            #limy = c(-2.5, 2.75),, #Llimy[[ism]], 
                                            #limx = #c(-0.05, 0.35), 
                                            titolx = NULL, titoly = paste0('Δt2m ',th,'h (°C)'), 
                                            titol = paste0(titol, '\n',titol_perc,'\n', titol_mean), #Ltitol_HW[[ihw]], #paste0('HW = ', ihw, ' ', titol_SM), 
                                            titol_fill = 'Percentage \nof positive \nΔt2m\n  ', 
                                            limits_fill = c(0,100), 
                                            midpoint = 50,
                                            redblue = T, size.text = 30,
                                            size.title = 30, legend.key.width = 3)

            Lplots[[kk]] <- grafic# + geom_line(data = dHW,aes(x = date, y = intensity),linewidth = 2)
            kk <- kk + 1

        }
        nom <- paste0(plotsfolder, 'boxplot_evolution_',ireg,'_DT_at_',th,'h.jpeg')
        multiplot <- ggarrange(plotlist = Lplots,ncol =1,nrow = kk-1,legend='right', common.legend = T) + 
                        theme(plot.margin = unit(c(1,3,1,1), unit = "cm"))
        jpeg(filename = nom, width = 2000, height = 3000)
            print(annotate_figure(multiplot, 
                            top = text_grob(paste0(ireg, ' t2m at ',th,'h'), 
                                            color = "black",
                                            face = "plain", 
                                            size = 40, 
                                            vjust = 1)))
        dev.off()
    }
}
        
