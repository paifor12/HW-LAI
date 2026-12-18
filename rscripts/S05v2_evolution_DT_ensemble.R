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
SCRIPT <- 'S05'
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
get_maxmin_df <- function(X, mask, nom, tcol){
            X[mask == 0] <- NA

             dout <- data.frame(varid = nom, 
                              t = seq_along(tcol), 
                              date = tcol,
                              mean = apply(X, 3, mean, na.rm = T), 
                              P95 = apply(X, 3, quantile, 0.95, na.rm = T), 
                              P05 = apply(X, 3, quantile, 0.05, na.rm = T))
             
            return(dout)
        }

tcol <- seq.Date(from = as.Date('2025-06-12'), 
                  to = as.Date('2025-08-22'), by = 'days')
library('sandwich')
library(lmtest)

for (th in c('00', '12')){


    fexp <- paste0(datafolder,'ensmean/t2m_SM_iwqk_2025-06-12_to_2025-08-22_',th,'_ensmean_WMED.nc')
    ncexp <- nc_open(fexp)
    t2m_exp <- ncvar_get(ncexp, 'var167') - 273.15
    nc_close(ncexp)

    fctl <- paste0(datafolder,'ensmean/t2m_SM_iwsq_2025-06-12_to_2025-08-22_',th,'_ensmean_WMED.nc')
    ncctl <- nc_open(fctl)
    t2m_ctl <- ncvar_get(ncctl, 'var167') - 273.15
    nc_close(ncctl)

    DT <- t2m_exp - t2m_ctl

    t2m_exp[mask_WMED < 0.5] <- NA
    t2m_ctl[mask_WMED < 0.5] <- NA
    DT[mask_WMED < 0.5] <- NA

    fmask <- paste0(datafolder, 'land-sea_mask_exp_WMED_regions.nc')
    ncin <- nc_open(filename = fmask)
    dout <- data.frame()
    size.title <- 25
    size.text <- 25
    legend.key.width <- 2
    for (ireg in c('IP', 'CWE', 'NWE', 'CE')){
        print(c(th, ireg))
        mask <- ncvar_get(nc = ncin, varid = ireg)

        dexp <- get_maxmin_df(X = t2m_exp, mask = mask, nom = 'exp', tcol = tcol)
        dctl <- get_maxmin_df(X = t2m_ctl, mask = mask, nom = 'ctl', tcol = tcol)
        ddif <- get_maxmin_df(X = DT, mask = mask, nom = 'diff', tcol = tcol)
        ddif$posneg <- ifelse(ddif$mean > 0, 1, -1)
        ddif$posneg <- as.factor(ddif$posneg)
        dout <- rbind(dexp, dctl)
        perc_pos <- round(100*(sum(ddif$posneg == 1))/length(ddif$mean),0)
        ## TEST 1: la mitjana de A és més gran que la de B?
#         # Test H0: mean difference <= 0
# #      H1: mean difference > 0
        aux <- DT
        aux[mask == 0] <- NA
        D <- aux
        model <- lm(D ~ 1)
        # HAC standard errors to account for autocorrelation
        lag_nw <- floor(4 * (length(D) / 100)^(2/9))
        V <- NeweyWest(model, lag = lag_nw,
                    prewhite = FALSE, adjust = TRUE)

        result <- coeftest(model, vcov. = V)

        estimate <- unname(coef(model)[1])
        se <- sqrt(V[1, 1])
        t_stat <- estimate / se
        df <- length(D) - 1

        # One-sided test
        p_value <- pt(t_stat, df = df, lower.tail = FALSE)

        cat("Mean difference (A - B):", estimate, "\n")
        cat("HAC standard error:", se, "\n")
        cat("One-sided p-value:", p_value, "\n")

        sig_title <- paste0('Avg DT: ', mean(D, na.rm = T), ' (pvalue ',round(p_value,2),')')
        test1 <- paste0(round(estimate, 2), ' (',round(p_value,2),')')
## To see where A tends to be warmer, calculate the mean diff at each grid cell:

      ## TEST 2: la mitjana diària és més gran en A que en B?
      d_t <- apply(D, 3, mean, na.rm = T)
      d_t <- d_t[is.finite(d_t)]

      model <- lm(d_t ~ 1)

      lag_nw <- floor(4 * (length(d_t) / 100)^(2 / 9))
      lag_nw <- min(lag_nw, length(d_t) - 1)

      V <- NeweyWest(
        model,
        lag = lag_nw,
        prewhite = FALSE,
        adjust = TRUE
      )

      estimate <- unname(coef(model)[1])
      se <- sqrt(V[1, 1])

      # One-sided, asymptotic HAC test
      z_stat <- estimate / se
      p_value <- pnorm(z_stat, lower.tail = FALSE)

      cat("Mean daily spatial difference:", estimate, "\n")
      cat("HAC standard error:", se, "\n")
      cat("One-sided p-value:", p_value, "\n")
      test2 <- paste0(round(estimate, 2), ' (',round(p_value,2),')')

      #### FI TEST 2
        grafic1 <- ggplot() + 
                  geom_line(data = dout, aes(x=date, y = mean, group = varid, linetype = varid), linewidth = 1, color = 'black') + 
                  geom_line(data = dout, aes(x=date, y = P05, group = varid, linetype = varid), linewidth = 1, color = 'grey80') + 
                  geom_line(data = dout, aes(x=date, y = P95, group = varid, linetype = varid), linewidth = 1, color = 'grey80') + 
                  theme_bw() + 
                  scale_y_continuous('Temperature (°C)')+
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
                   geom_line(data = ddif, aes(x = date, y = mean)) +
                   geom_line(data = ddif, aes(x = date, y = P05)) +
                   geom_line(data = ddif, aes(x = date, y = P95)) +

                   geom_point(data = ddif, aes(x=date, y = mean, color = posneg, size = 3))+
                  scale_color_manual(values = c( 'blue','red'))+
                  theme_bw() +  
                  
                  scale_y_continuous('Texp - Tctl (°C)')+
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
            
        Lplots <- list('1'=grafic1, '2'=grafic2)
        nom <- paste0(plotsfolder, SCRIPT,'_ts_DT_',th,'_',ireg,'.jpeg')
        titol <- paste0(ireg, ' ', th, 'h (', SCRIPT,')\n', perc_pos, '% days with DT > 0; Mean DT: ',test1,'; Daily mean DT: ', test2,'\n')

        multiplot <- ggarrange(plotlist = Lplots,ncol =1,nrow = 2,common.legend = F) + 
                        theme(plot.margin = unit(c(1,1,1,1), unit = "cm"))
        jpeg(filename = nom, width = 1500, height = 800)
        
        print(annotate_figure(multiplot, top = text_grob(titol, 
                                                    color = "black",
                                                    face = "plain",   
                                                    size = 35, vjust = 1)))
        dev.off()


    }
    nc_close(ncin)
}




