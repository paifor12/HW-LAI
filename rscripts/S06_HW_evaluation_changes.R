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
SCRIPT <- 'S06'

##############################################################
# VARIABLE INITIALIZATION 
##############################################################

vtarget_dates <- as.character(format.Date(seq.Date(from = as.Date('2025-06-12'), 
                  to = as.Date('2025-08-22'), by = 'days'), '%Y-%m-%d'))

# MASK
fmask <- paste0(datafolder, 'land-sea_mask_exp_WMED.nc')
ncin <- nc_open(filename = fmask)
mask_WMED <- ncvar_get(nc = ncin, varid = 'var172')
mask_WMED[mask_WMED < 0.5] <- 0
mask_WMED[mask_WMED >= 0.5] <- 1

lat <- ncvar_get(nc = ncin, varid = 'lat')
lon <- ncvar_get(nc = ncin, varid = 'lon')
# TRANSFORM LON
lon2 <- lon
lon2[which(lon >= 180)] <- lon[lon >= 180] - 360
nlon <- length(lon)
nlat <- length(lat)
ntt <- length(vtarget_dates)

Lexpid <- list('iwsq'='control',  'iwqk' = 'exp' )

fmask <- paste0(datafolder, 'land-sea_mask_exp_WMED_regions.nc')
ncin <- nc_open(filename = fmask)
Lmask <- list()
for (ireg in c('IP', 'CWE', 'NWE', 'CE')){
    Lmask[[ireg]] <- ncvar_get(ncin, varid = ireg)
}


##############################################################
# MAIN
##############################################################
Ltitols <- c('intensity'='HW intensity')
Lunitats <- c('intensity'='°C')
Lint <- list()
LHWD <- list()
Lmean_pers <- list()
Lmax_pers <- list()
for(iexp in c('iwqk', 'iwsq')){
    fHWD <- paste0(datafolder, 'newHWD_',iexp,'_WMED.nc')
    ncin <- nc_open(fHWD)

    HWD <- ncvar_get(ncin, 'HWD')


    aux <- ncvar_get(ncin, 'intensity')
    aux[HWD == 0] <- NA
    Lint[[Lexpid[[iexp]]]] <- aux
    LHWD[[Lexpid[[iexp]]]] <- HWD
    nc_close(ncin)

    mean_pers <- array(NA, dim = c(nlon, nlat))
    max_pers <- array(NA, dim = c(nlon, nlat))

    for(ii in 1:nlon){
        for(jj in 1:nlat){
            if(mask_WMED[ii,jj] == 1){ 
                if(sum(HWD[ii,jj,])>2){
                    vpers <- c()
                    pers <- 0
                    Xts <- which(HWD[ii,jj,] == 1)
                    for(tt in 1:(length(Xts)-1)){
                        pers <- pers + 1
                        if((Xts[tt+1] - Xts[tt]) > 2){
                            vpers <- c(vpers, pers)
                            pers <- 0
                        }
                    }
                    if(pers > 0){
                        vpers <- c(vpers, pers+1)
                    }
                    mean_pers[ii,jj] <- mean(vpers)
                    max_pers[ii,jj] <- max(vpers)
                }
            }
        }
    }
    Lmean_pers[[Lexpid[[iexp]]]] <- mean_pers
    Lmax_pers[[Lexpid[[iexp]]]] <- max_pers

}
#60, 320

### Compute difference
mean_Dint <- apply(Lint[['exp']] - Lint[['control']], c(1,2), mean, na.rm = T)
dif_meanpers <- Lmean_pers[['exp']] - Lmean_pers[['control']] 
dif_maxpers <- Lmax_pers[['exp']] - Lmax_pers[['control']] 
dif_NHWD <- apply(LHWD[['exp']], c(1,2), 'sum', na.rm = T) - apply(LHWD[['control']], c(1,2), 'sum', na.rm = T)
dif_mean_intensity <- apply(Lint[['exp']], c(1,2), 'mean', na.rm = T) - apply(Lint[['control']], c(1,2), 'mean', na.rm = T)
LX <- list('mean_Dint'=mean_Dint,
              'dif_meanpers'=dif_meanpers, 'dif_maxpers'=dif_maxpers, 
              'dif_NHWD'=dif_NHWD, 'dif_mean_intensity'=dif_mean_intensity)

Lunitats <- list('mean_Dint'='°C',
              'dif_meanpers'='Days', 'dif_maxpers'='Days', 
              'dif_NHWD'='Days', 'dif_mean_intensity'='°C')
Llimits <- list('mean_Dint'=c(-1,1),
              'dif_meanpers'=c(-5,5), 
              'dif_maxpers'=c(-5,5), 
              'dif_NHWD'=c(-5,5), 
              'dif_mean_intensity'=c(-1,1))
kk <- 1
Lplots <- list()
for(varid in names(LX)){
    X <- LX[[varid]]
    Lplots[[kk]] <- get_map_X_reggrid(nom = '',
                    X = X, 
                    lon = lon2, 
                    lat = lat,
                    titol= paste0(varid),
                    subtitol = NULL, 
                    redblue = F,  
                    colors_llegenda = c('black','purple','dodger blue', 'white','yellow', 'red', 'black'),

                    limits = Llimits[[varid]],               
                    titol_llegenda=Lunitats[[varid]], 
                    legend.position = 'bottom', legend.direction = 'horizontal',
                    legend.key.width = 2, legend.key.height = 1,
                    plot.width=2000, plot.height=1000,
                    size.text=30, size.title=35, 
                    print.plot = F, return.plot = T,
                    breaks_color = NULL, 
                    plot.margin = rep(0.75, 4))
    kk <- kk + 1
}
titol <- paste0('(',SCRIPT,') experiment - control')
nom <- paste0(plotsfolder,SCRIPT ,'_map_HW_difference.jpeg')
multiplot <- ggarrange(plotlist = Lplots,ncol =3,nrow = 2,legend='bottom', common.legend = F) + 
                theme(plot.margin = unit(c(1,1,1,1), unit = "cm"))
jpeg(filename = nom, width = 2500, height = 2000)
print(annotate_figure(multiplot, top = text_grob(titol, 
                                            color = "black",
                                            face = "plain",   
                                            size = 25, vjust = 1)))
dev.off()   

Llimits <- list('mean_int'=c(0, 4),
                'meanpers'=c(0,20), 'maxpers'=c(0,30), 
                'NHWD'=c(0,72))

for(iexp in c('exp', 'control')){
    Liexp <- list('mean_int'=apply(Lint[[iexp]], c(1,2), mean, na.rm = T),
                'meanpers'=Lmean_pers[[iexp]], 
                'maxpers'=Lmax_pers[[iexp]], 
                'NHWD'=apply(LHWD[['exp']], c(1,2), 'sum', na.rm = T))

    Lunitats <- list('mean_int'='°C',
                'meanpers'='Days', 'maxpers'='Days', 
                'NHWD'='Days')
    kk <- 1
    Lplots <- list()
    for(varid in names(Liexp)){
        X <- Liexp[[varid]]
        X[X == 0] <- NA
        print(c(iexp, varid, range(X, na.rm = T)))
        Lplots[[kk]] <- get_map_X_reggrid(nom = '',
                        X = X, 
                        lon = lon2, 
                        lat = lat,
                        titol= paste0(varid),
                        subtitol = NULL, 
                        redblue = F, 
                        colors_llegenda = c('purple','dodger blue', 'lime green','yellow', 'red', 'black'),
                        limits = Llimits[[varid]],       
                        titol_llegenda=Lunitats[[varid]], 
                        legend.position = 'bottom', legend.direction = 'horizontal',
                        legend.key.width = 2, legend.key.height = 1,
                        plot.width=2000, plot.height=1000,
                        size.text=30, size.title=35, 
                        print.plot = F, return.plot = T,
                        breaks_color = NULL, 
                        plot.margin = rep(0.75, 4))
        kk <- kk + 1
    }
    titol <- paste0('(',SCRIPT,') ',iexp)
    nom <- paste0(plotsfolder,SCRIPT ,'_map_HW_',iexp,'.jpeg')
    multiplot <- ggarrange(plotlist = Lplots,ncol =2,nrow = 2,legend='bottom', common.legend = F) + 
                    theme(plot.margin = unit(c(1,1,1,1), unit = "cm"))
    jpeg(filename = nom, width = 1500, height = 1300)
    print(annotate_figure(multiplot, top = text_grob(titol, 
                                                color = "black",
                                                face = "plain",   
                                                size = 25, vjust = 1)))
    dev.off() 
}
  

### TIMESERIES FOR EACH REGION
tcol <- seq.Date(from = as.Date('2025-06-12'), 
    to = as.Date('2025-08-22'), by = 'days')
size.title <- 25
size.text <- 25
legend.key.width <- 4
for(ireg in c('IP', 'CWE', 'NWE', 'CE')){

    Lytitle <- list('intensity'='Temperature (°C)', 
                    'size'=paste0('Area of ', ireg, '(%)' ))

    mask_ireg <- Lmask[[ireg]]
    fsize <- 100/sum(mask_ireg)
    for(varid in c('intensity', 'size')){
        dout_mean <- data.frame()
        dout_dif <- data.frame()
        print(c(ireg, varid))
        if(varid == 'intensity'){
           aux_exp <- Lint[['exp']]
           aux_control <- Lint[['control']]
        }else{
           aux_exp <- LHWD[['exp']]
           aux_control <- LHWD[['control']]
        }
        aux_exp[mask_ireg == 0] <- NA
        aux_control[mask_ireg == 0] <- NA
        if(varid == 'intensity'){

            newcols_exp <- data.frame('varid' = varid, 
                                  'iexp' = 'exp',
                                  'date'=tcol,
                                  'value'=apply(aux_exp, 3, mean, na.rm = T))
                                #   , 
                                #   'P05'=apply(aux_exp, 3, quantile, 0.05, na.rm = T), 
                                #   'P95'=apply(aux_exp, 3, quantile, 0.95, na.rm = T))

           newcols_control <- data.frame('varid' = varid, 
                                  'iexp' = 'control',
                                  'date'=tcol,
                                  'value'=apply(aux_control, 3, mean, na.rm = T))
                                #   , 
                                #   'P05'=apply(aux_control, 3, quantile, 0.05, na.rm = T), 
                                #   'P95'=apply(aux_control, 3, quantile, 0.95, na.rm = T))

           newcols_dif <- data.frame('varid' = varid, 
                                  'iexp' = 'difference',
                                  'date'=tcol,
                                  'difference'= apply(aux_exp, 3, mean, na.rm = T) - apply(aux_control, 3, mean, na.rm = T))

        }else{
            newcols_exp <- data.frame('varid' = varid, 
                                  'iexp' = 'exp',
                                  'date'=tcol,
                                  'value'=fsize*apply(aux_exp, 3, sum, na.rm = T))

           newcols_control <- data.frame('varid' = varid, 
                                  'iexp' = 'control',
                                  'date'=tcol,
                                  'value'=fsize*apply(aux_control, 3, sum, na.rm = T))

           newcols_dif <- data.frame('varid' = varid, 
                                  'iexp' = 'difference',
                                  'date'=tcol,
                                  'difference'= fsize*apply(aux_exp, 3, sum, na.rm = T) - fsize*apply(aux_control, 3, sum, na.rm = T))

        }
        dout_mean <- rbind(dout_mean, newcols_control, newcols_exp)
        newcols_dif$posneg <- as.factor(ifelse(newcols_dif$difference > 0, 1, -1))
        dout_dif <- newcols_dif

        grafic1 <- ggplot() + 
                  geom_line(data = dout_mean, aes(x=date, y = value, group = iexp, linetype = iexp), linewidth = 1, color = 'black') + 
                #   geom_line(data = dout, aes(x=date, y = P05, group = varid, linetype = varid), linewidth = 1, color = 'grey80') + 
                #   geom_line(data = dout, aes(x=date, y = P95, group = varid, linetype = varid), linewidth = 1, color = 'grey80') + 
                  theme_bw() + 
                  scale_y_continuous(Lytitle[[varid]])+
                  scale_x_date(NULL, expand = c(0,0))+  
                  theme(plot.title = element_text(face="plain", size=size.title, hjust=0.5, color='black'),
                    axis.title = element_text(face="plain", size=size.title, hjust=0.5, color='black'),
                    axis.text = element_text(size=size.text, color='black'),
                    legend.key.width = unit(legend.key.width,'cm'), 
                    legend.position = 'none', 
                    panel.grid.major = element_line(colour = "gray80", linewidth = 0.75),

                    legend.text = element_text(size=size.text, color='black'),
                    legend.title = element_text(size=size.text,  color='black'))
        
        grafic2 <- ggplot() + 
                   geom_line(data = dout_dif, aes(x = date, y = difference)) +
                #    geom_line(data = ddif, aes(x = date, y = P05)) +
                #    geom_line(data = ddif, aes(x = date, y = P95)) +

                   geom_point(data = dout_dif, aes(x=date, y = difference, color = posneg, size = 3))+
                  scale_color_manual(values = c( 'blue','red'))+
                  theme_bw() +  
                  
                  scale_y_continuous('exp - control')+
                  scale_x_date(NULL, expand = c(0,0))+  

                  theme(plot.title = element_text(face="plain", size=size.title, hjust=0.5, color='black'),
                    axis.title = element_text(face="plain", size=size.title, hjust=0.5, color='black'),
                    axis.text = element_text(size=size.text, color='black'),
                    legend.key.width = unit(legend.key.width,'cm'), 
                    panel.grid.major = element_line(colour = "gray80", linewidth = 0.75),
                    panel.grid.minor = element_line(colour = "gray80", linewidth = 0.75),

                    legend.position = 'none', 
                    legend.text = element_text(size=size.text, color='black'),
                    legend.title = element_text(size=size.text,  color='black'))
    perc_pos <- round(100*sum(dout_dif$posneg == 1, na.rm = T)/72,0)
    Lplots <- list('1'=grafic1, '2'=grafic2)
        nom <- paste0(plotsfolder, SCRIPT,'_ts_HW_comparison_',varid,'_',ireg,'.jpeg')
        titol <- paste0(ireg,' ',varid ,' (', SCRIPT,')\n', perc_pos, '% days with difference > 0\n')

        multiplot <- ggarrange(plotlist = Lplots,ncol =1,nrow = 2,common.legend = F) + 
                        theme(plot.margin = unit(c(1,1,1,1), unit = "cm"))
        jpeg(filename = nom, width = 1500, height = 800)
        
        print(annotate_figure(multiplot, top = text_grob(titol, 
                                                    color = "black",
                                                    face = "plain",   
                                                    size = 35, vjust = 1)))
        dev.off()

    }
    
                

}


### PDF
Lytitle <- list('intensity'='Temperature (°C)', 
                'size'='points')
for(ireg in c('IP', 'CWE', 'NWE', 'CE')){
    mask_ireg <- Lmask[[ireg]]
    fsize <- 100/sum(mask_ireg)
    Ldplot <- list()
    for(ivar in names(Lvars)){
        Ldplot[[ivar]] <- data.frame()
    }
    for(iexp in c('iwqk', 'iwsq')){
    
        fHWD <- paste0(datafolder, 'newHWD_',iexp,'_WMED.nc')
        ncin <- nc_open(fHWD)

        HWD <- ncvar_get(ncin, 'HWD')
        int <- ncvar_get(ncin, 'intensity')
        int[HWD == 0] <- NA
        int[mask_ireg == 0] <- NA

        print(range(int, na.rm = T))
        HWD[mask_ireg == 0] <- NA


        Lvars <- list('freq' = as.vector(apply(HWD, c(1,2), sum, na.rm = T)), 
                      'size' = apply(HWD, 3, sum, na.rm = T)*fsize, 
                      'int' = as.vector(int))

        for(ivar in names(Lvars)){
            vx <-  Lvars[[ivar]]
            vx <- na.omit(vx)
            print(c(iexp, ivar, range(vx, na.rm = T)))

            newrows <- data.frame(varid = ivar,
                                  group = Lexpid[[iexp]],
                                  x = vx)

            Ldplot[[ivar]] <- rbind(Ldplot[[ivar]], newrows)

        }


    }

    size.title <- 25
    size.text <- 25
    Lstep <- list('int'=0.5, 'freq'=1, 'size'=5)
    Ltitle <- list('int'='Intensity', 'freq'='Number of HW days', 'size'=paste0('Area of ',ireg))
    Lxtitle <- list('int'='Intensity (°C)', 'freq'='Total number of HW days', 'size'='Daily size')
    kk <- 1
    for(ivar in names(vvars)){
        print(c(ivar, range(Ldplot[[ivar]][['x']], na.rm = T)))
        rivar <- range(Ldplot[[ivar]]$x)
        vbins <- seq(floor(rivar[1]),ceiling(rivar[2]) + Lstep[[ivar]], Lstep[[ivar]])

        dexp <- filter(Ldplot[[ivar]], group == 'exp')
        prob_exp <- get_hist(dexp$x, vbins, prob = T, group = 'exp')


        dcontrol <- filter(Ldplot[[ivar]], group == 'control')
        prob_control <- get_hist(dcontrol$x, vbins, prob = T, group = 'control')


        dplot <- rbind(prob_exp, prob_control)
        Lplots[[kk]] <- ggplot() + 
                    geom_line(data = dplot, aes(x = x, y = y, group = group, color = group))+
                    ggtitle(paste0(Ltitle[[ivar]], '  exp: ', round(mean(dexp$x), 2), ' control: ', round(mean(dcontrol$x),2))) + 
                    scale_y_continuous('Probability (%)') + 
                    scale_x_continuous(Lxtitle[[ivar]]) +
                    scale_color_manual(NULL, values = c('red', 'blue')) + 
                    theme(plot.title = element_text(face="plain", size=size.title, hjust=0.5, color='black'),
                    axis.title = element_text(face="plain", size=size.title, hjust=0.5, color='black'),
                    axis.text = element_text(size=size.text, color='black'),
                    panel.grid.major = element_line(colour = "gray80", linewidth = 0.75),
                    panel.grid.minor = element_line(colour = "gray80", linewidth = 0.75),
                    legend.text = element_text(size=size.text, color='black'),
                    legend.title = element_text(size=size.text,  color='black'))
        kk <- kk + 1

    }
    nom <- paste0(plotsfolder, SCRIPT,'_PDF_HW_comparison_',ireg,'.jpeg')
    titol <- paste0(' (', SCRIPT,') ',ireg, ' Probability distribution')

    multiplot <- ggarrange(plotlist = Lplots,ncol =3,nrow = 1,common.legend = T) + 
                    theme(plot.margin = unit(c(1,1,1,1), unit = "cm"))
    jpeg(filename = nom, width = 3000, height = 800)
    print(annotate_figure(multiplot, top = text_grob(titol, 
                                                color = "black",
                                                face = "plain",   
                                                size = 35, vjust = 1)))
    dev.off()
}


## PDF of the difference
### PDF
Lytitle <- list('intensity'='Temperature (°C)', 
                'size'='points')
for(ireg in c('IP', 'CWE', 'NWE', 'CE')){
    mask_ireg <- Lmask[[ireg]]
    fsize <- 100/sum(mask_ireg)

    X_HWD <- list()
    X_int <- list()
    for(iexp in c('iwqk', 'iwsq')){
    
        fHWD <- paste0(datafolder, 'newHWD_',iexp,'_WMED.nc')
        ncin <- nc_open(fHWD)

        HWD <- ncvar_get(ncin, 'HWD')
        int <- ncvar_get(ncin, 'intensity')
        int[HWD == 0] <- 0
        int[mask_ireg == 0] <- NA

        print(range(int, na.rm = T))
        HWD[mask_ireg == 0] <- NA
        X_HWD[[Lexpid[[iexp]]]] <- HWD
        X_int[[Lexpid[[iexp]]]] <- int
    }

    vfreq <- apply(X_HWD[['exp']], c(1,2), sum, na.rm = T) - apply(X_HWD[['control']], c(1,2), sum, na.rm = T)
    vfreq <- as.vector(vfreq)

    vsize <- (apply(X_HWD[['exp']], 3, sum, na.rm = T)-apply(X_HWD[['control']], 3, sum, na.rm = T))*fsize 


    vint <- as.vector(X_int[['exp']]-X_int[['control']])
    vint <- na.omit(vint)

    Lvars <- list('freq' = vfreq, 
                    'size' = vsize,
                    'int' = vint)

    size.title <- 25
    size.text <- 25
    Lstep <- list('int'=0.5, 'freq'=1, 'size'=5)
    Ltitle <- list('int'='Intensity', 'freq'='Number of HW days', 'size'=paste0('Area of ',ireg))
    Lxtitle <- list('int'='Intensity (°C)', 'freq'='Total number of HW days', 'size'='Daily size')
    kk <- 1
    Lplots <- list()
    for(ivar in names(Lvars)){
        rivar <- range(Lvars[[ivar]])
        vbins <- seq(floor(rivar[1]),ceiling(rivar[2]) + Lstep[[ivar]], Lstep[[ivar]])

        dplot <- get_hist(Lvars[[ivar]], vbins = vbins, prob = T, group = NULL)

        Lplots[[kk]] <- ggplot() + 
                    geom_line(data = dplot, aes(x = x, y = y))+
                    ggtitle(paste0(Ltitle[[ivar]])) + 
                    scale_y_continuous('Probability (%)') + 
                    scale_x_continuous(Lxtitle[[ivar]]) +
                    scale_color_manual(NULL, values = c('red', 'blue')) + 
                    theme(plot.title = element_text(face="plain", size=size.title, hjust=0.5, color='black'),
                    axis.title = element_text(face="plain", size=size.title, hjust=0.5, color='black'),
                    axis.text = element_text(size=size.text, color='black'),
                    panel.grid.major = element_line(colour = "gray80", linewidth = 0.75),
                    panel.grid.minor = element_line(colour = "gray80", linewidth = 0.75),
                    legend.text = element_text(size=size.text, color='black'),
                    legend.title = element_text(size=size.text,  color='black'))
        kk <- kk + 1

    }
    nom <- paste0(plotsfolder, SCRIPT,'_PDF_difference_HW_comparison_',ireg,'.jpeg')
    titol <- paste0(' (', SCRIPT,') ',ireg, ' Probability distribution of experiment - control')

    multiplot <- ggarrange(plotlist = Lplots,ncol =3,nrow = 1,common.legend = T) + 
                    theme(plot.margin = unit(c(1,1,1,1), unit = "cm"))
    jpeg(filename = nom, width = 3000, height = 800)
    print(annotate_figure(multiplot, top = text_grob(titol, 
                                                color = "black",
                                                face = "plain",   
                                                size = 35, vjust = 1)))
    dev.off()
}
