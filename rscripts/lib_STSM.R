# Llibreria projecte HW-SPEEDY
# Laura Paredes-Fortuny (l.paredes-fortuny@meteo.ub.edu)
# Last update: 2026-04-30
# Llista de funcions disponibles: 
# get_parameters
# get_quickplot_map_nolatlon
# three_consecutive_days
# get_df
# get_map_X_reggrid
# get_plot_PDF_groups
################################################################################
################################################################################
get_hist <- function(xin, vbins = NULL, bin_size = 1, prob = T, group = NULL){

  if(is.null(vbins)){
    rivar <- range(xin)
    vbins <- seq(floor(rivar[1]),ceiling(rivar[2]) + bin_size, bin_size)
  }
    nbins <- length(vbins) 
    xout <- array(0, dim = nbins)
    for(x in xin){
        ii <- which(vbins >= x)[1]
        if(ii > nbins){
            print('ERROR!! Range massa petit')
        }
        xout[ii] <- xout[ii] + 1
    }
    if(prob){
        xout <- xout*100/sum(xout)
    }

    dout <- data.frame(x = vbins, y = xout)

    if(!is.null(group)){
        dout$group <- group
    }
    return(dout)
}
load_ncdata <- function(fname, mask_region = NULL, th_mask = NULL, out_value = NA, mask_HWD = NULL, vec_varid = NULL){
  ncin <- nc_open(fname)
  Lvars <- list()
  if (is.null(vec_varid)){
      vec_varid <- names(ncin$var)
  }

  for(varid in vec_varid){
    print(paste0('Loading ', varid,' ...'))
    aux <- ncvar_get(ncin, varid)

    if(!is.null(mask_region)){

      if(!identical(dim(mask_region)[1:2],dim(aux)[1:2])){
        stop('Error: mask_region has different lat lon than nc variable!')
      }
      aux[mask_region < th_mask] <- out_value
    }

    if(!is.null(mask_HWD)){
      if(!identical(dim(mask_HWD),dim(aux))){
        print('Dims mask_HWD:')
        print(dim(mask_HWD))
        print('Dims aux:')
        print(dim(aux))
        stop('Error: mask_HWD has different dims than nc variable!')
      }
      aux[mask_HWD == 0] <- out_value
    }
    Lvars[[varid]] <- aux
  }
  nc_close(ncin)
  return(Lvars)
}
################################################################################
################################################################################
get_parameters <- function(file_parameters){
  dparam <- read.table(file=file_parameters,header=F,sep ='/',row.names = 1,
                       comment.char = '#')
  for (i in rownames(dparam)) {
    if (dparam[i,2] == 'str') {
      assign(x = i, value = dparam[i,1], envir = globalenv())
    }else if (dparam[i,2] == 'num') {
      assign(x = i, value = as.numeric(dparam[i,1]), envir = globalenv())
    }
  }
}

################################################################################
get_quickplot_map_nolatlon <- function(X, nom = NULL, plot_colors = NULL,
                                       titol = NULL, limits = NULL){
  library(ggplot2)
  lon <- 1:dim(X)[1]
  lat <- 1:dim(X)[2]
  dades <- get_df(X = X, lon = lon, lat = lat)
  ncolors <- length(unique(dades$value))
  # colors <- pal(ncolors)
  if (is.null(plot_colors)) {
    pal <- colorRampPalette(c('white', 'red', 'blue'))
    vector_colors <- pal(ncolors)
  }else{
    vector_colors <- plot_colors
  }
  grafic <- ggplot()+
    geom_raster(data=dades, aes(x=lons, y=lats, fill=value))+
    # scale_fill_gradientn(NULL, colours = pal(ncolors)) + 
    scale_fill_gradientn(NULL, colours = vector_colors, limits = limits) + 
    
    ggtitle(titol)
  
  if (!is.null(nom)) {
    jpeg(filename = nom)
    print(grafic)
    dev.off()
  }else{
    return(grafic)
  }
}
################################################################################
three_consecutive_days <- function(X) {
  # X és array [lat, lon, days] amb 0/1
  
  # Desplaçaments en el temps
  X1 <- X[,, 1:(dim(X)[3]-2)]
  X2 <- X[,, 2:(dim(X)[3]-1)]
  X3 <- X[,, 3:dim(X)[3]]
  
  # Detectem seqüències de 3 consecutius
  # (1 només on hi ha 1*1*1)
  consec <- X1 * X2 * X3
  
  # Ara hem d'assignar aquestes deteccions a les tres posicions originals
  Xnew <- array(0, dim(X))
  Xnew[,, 1:(dim(X)[3]-2)] <- Xnew[,, 1:(dim(X)[3]-2)] + consec
  Xnew[,, 2:(dim(X)[3]-1)] <- Xnew[,, 2:(dim(X)[3]-1)] + consec
  Xnew[,, 3:dim(X)[3]]     <- Xnew[,, 3:dim(X)[3]]     + consec
  
  # Convertir tot >1 a 1
  Xnew[Xnew > 1] <- 1
  
  return(Xnew)
}
################################################################################
get_df <- function(X, lon, lat){
  
  nlon <- length(lon)
  nlat <- length(lat)
  value <- vector(length = nlon*nlat)
  lats <- vector(length = nlon*nlat)
  lons <- vector(length = nlon*nlat)
  kk <- 1
  for (ii in 1:nlon) {
    for (jj in 1:nlat) {
      value[kk] <- X[ii,jj]
      lats[kk] <- lat[jj]
      lons[kk] <- lon[ii]
      kk <- kk + 1
    }
  }
  dades <- data.frame(lons, lats, value)
  dades <- dades[complete.cases(dades),]
  return(dades)
}
################################################################################
strMajuscula <- function(x){
  xhead <- toupper(strsplit(x, split = '')[[1]][1])
  xtail <- paste0(strsplit(x, split = '')[[1]][-1], collapse = '')
  return(paste0(xhead, xtail))
}
################################################################################
get_map_X_reggrid <- function(nom, X, lon, lat, titol=NULL, subtitol = NULL,
                              redblue = F,
                              breaks = waiver(), limits = NULL, ytitol = NULL,
                              titol_llegenda=NULL, colors_llegenda=NULL,
                              legend.position = 'bottom', legend.direction = 'horizontal',
                              legend.key.width = 4, legend.key.height = 1,
                              plot.width=1100, plot.height=650,
                              size.text=45, size.title=35, 
                              limits_lat = NULL,
                              limits_lon = NULL,
                              print.plot = T, return.plot = F,
                              breaks_color = NULL, 
                              plot.margin = rep(0.75, 4)) {
  
  dades <- get_df(X = X, lon = lon, lat = lat)
  world <- map_data("world")
  
  if (is.null(limits)) {
    limits <- range(dades$value)
  }
  
  if (is.null(colors_llegenda)) {
    
    pal <- colorRampPalette(c('white','dodger blue', 'lime green','yellow', 'red', 'black'))
    #pal <- colorRampPalette(c('dodger blue', 'lime green','yellow', 'red', 'black', 'black'))

  }else{
    pal <- colorRampPalette(colors_llegenda)
  }
  if (is.null(limits_lat)) {
    limits_lat <- range(lat)
  }
  if (is.null(limits_lon)) {
    limits_lon <- range(lon)
  }
  
  ncolors <- 200
  
  grafic <- ggplot() +
    geom_tile(data = dades, 
              aes(x=lons, y=lats, fill=value))+
    # geom_point(data=dades, aes(x=lons, y=lats, color=value), shape = 19, size = 5)+
    geom_map(data = world, map = world, aes(map_id = region),
             color = "black", fill = "transparent", linewidth = 1)+
    theme_bw() +
    ggtitle(label = titol, subtitle = subtitol)+
    scale_x_continuous(expand=c(0,0), limits = limits_lon) +
    scale_y_continuous(name = ytitol, expand=c(0,0), limits = limits_lat) +
    {if(redblue)scale_fill_gradient2(name = titol_llegenda, 
                                    low="#0505ab",
                                    high="#8a0000", 
                                    mid="white",
                                    limits = limits, 
                                    na.value = 'grey70')}+
    {if(!redblue)scale_fill_gradientn(name = titol_llegenda,
                                      colours = pal(ncolors),
                                      breaks=breaks,
                                      limits = limits,
                                      na.value = 'brown')}+#,
    #guide = guide_colorbar(override.aes = list(legend.key.size =  unit(4,'cm')),
     #                      barheight = unit(legend.key.height,'cm'),
      #                     barwidth = unit(legend.key.width,'cm')))+
    theme(plot.title = element_text(face="plain", size=size.title, hjust=0.5, color='black'),
          plot.margin = unit(plot.margin, unit = 'cm'),
          plot.subtitle = element_text(size = floor(size.title), hjust=0.5, color='black'),
          axis.title.x = element_blank(), 
          axis.title.y = element_text(face="bold", size=size.title, hjust=0.5, color='black'),
          axis.text = element_text(size=size.text, color='black'),
          legend.position = legend.position,
          legend.direction = legend.direction, 
          legend.key.width = unit(legend.key.width,'cm'),
          legend.text = element_text(size=size.text, color='black'),
          legend.title = element_text(size=size.text,  color='black'),
          panel.grid.major = element_line(colour = "gray80", linewidth = 0.75))
  
  
  
  if (print.plot) {
    jpeg(nom, width = plot.width, height = plot.height)
    print(grafic)
    dev.off()
  }
  if (return.plot) {
    return(grafic)
  }
}

################################################################################
get_plot_PDF_groups <- function(taula, nom = NULL, 
                                xtitol = NULL,
                                ytitol= NULL, 
                                ztitol = NULL, 
                                xlim, 
                                ylim, 
                                titol, subtitol, values_color, 
                                legend.position = c(0.5, 0.9),
                                legend.direction = 'horizontal', 
                                plot.width = 750,
                                plot.height = 650, 
                                size.title = 25,
                                size.text = 20, 
                                print.plot = T, 
                                return.plot = F){
  grafic <- ggplot() + 
    geom_point(data = taula, aes(x = bins, y = prob, color = data_source), size = 2) + 
    geom_line(data = taula, aes(x = bins, y = prob, color = data_source, group = data_source), linewidth = 1) + 
    scale_x_continuous(name = xtitol, limits = xlim, expand = c(0,0)) + 
    scale_y_continuous(name = ytitol, limits = ylim, expand = c(0,0)) + 
    scale_color_manual(ztitol, values = values_color)+
    ggtitle(titol, subtitle = subtitol) +
    theme_bw() + 
    theme(plot.title = element_text(face = 'bold',size=size.title, hjust=0.5, color='black'),
          plot.subtitle = element_text(face = 'italic',size = floor(size.title*0.8), hjust=0.5, color='black'),
          axis.title.x = element_text(size=size.title, hjust=0.5, color='black'),
          axis.title.y = element_text(size=size.title, hjust=0.5, color='black'),
          axis.text = element_text(size=size.text, color='black'),
          legend.position = legend.position,
          legend.direction = legend.direction, 
          legend.key.width = unit(2,'cm'),
          legend.text = element_text(size=size.text, color='black'),
          legend.title = element_text(size=size.text,  color='black'),
          panel.grid.major = element_line(colour = "gray80", linewidth = 0.75))
  
  
  
  if (print.plot) {
    jpeg(nom, width = plot.width, height = plot.height)
    print(grafic)
    dev.off()
  }
  if (return.plot) {
    return(grafic)
  }
}


##############################################################
# NEW FUNCTIONS
##############################################################
add_colbin <- function(din, vbins, colX, colbin){
    din[[colbin]] <- NA

    nbins <- length(vbins)
    for (i in 1:(nbins-1)){
        din[[colbin]][(din[[colX]] >= vbins[i])&(din[[colX]] < vbins[i+1])] <- vbins[i]
    }

    din[[colbin]][din[[colX]] >= vbins[nbins]] <- vbins[nbins]
    return(din)

}


get_dstat <- function(din, col_group, col_X){
  library(dplyr)
    # dplyr required for {{col_group}}! (Alternatively, use: mean(.data[[col_X]]) and give column name as a sting in args)
    
    dstat <- din %>%
        group_by({{col_group}}) %>%
        summarise(Nvals = n(), 
                    mean = mean({{col_X}}), 
                    median = median({{col_X}}),
                    P25 = quantile({{col_X}}, probs = 0.25, type = 7), 
                    P75 = quantile({{col_X}}, probs = 0.75, type = 7), 
                    P05 = quantile({{col_X}}, probs = 0.05, type = 7), 
                    P95 = quantile({{col_X}}, probs = 0.95, type = 7),
                    sd = sd({{col_X}}), 
                    se_mean = sd({{col_X}})/sqrt(n()), 
                    CI1 = mean({{col_X}}) - 1.96 * sd({{col_X}})/sqrt(n()), 
                    CI2 = mean({{col_X}}) + 1.96 * sd({{col_X}})/sqrt(n()), 
                    weight =  (sqrt(n())/sd({{col_X}}))**2, 
                    perc_pos = 100*sum({{col_X}}>=0)/n(),
                    moda_posneg = c(1,-1)[which.max(c(sum({{col_X}}>=0), sum({{col_X}}<0)))])

    return(dstat)
}


print_boxplot_fill_nvals <- function(dstat, col_group, col_fill,
                                   limy = NULL, limx = NULL, 
                                   titolx = 'ΔLAI', titoly = 'Δt2m', titol = NULL, 
                                   titol_fill = NULL, redblue = F, alpha = 0.25,
                                   limits_fill, size.text = 30,midpoint = midpoint,
                                   size.title = 30, legend.key.width = 3){

    library(rlang) ## as_name
    str_col_fill <- as_name(ensym(col_fill))
    ncolors <- 200
    if  (is.null(titol_fill)){
        titol_fill <- str_col_fill
        }
  

    grafic <- ggplot() + 
                geom_hline(yintercept = 0, color = 'black', linewidth = 2)+
                geom_boxplot(stat = "identity", 
                             data = dstat,
                             aes(x = {{col_group}}, ymin = P05, ymax = P95, 
                                 lower = P25,  upper = P75,  middle = median, 
                                 group = {{col_group}}, fill = {{col_fill}}),
                             color = 'black', 
                             alpha = alpha) + 
                geom_errorbar(data = dstat, 
                              aes(x = {{col_group}}, ymin = CI1, ymax = CI2), 
                              alpha = 1, color = 'red', size = 1) + 
                geom_point(data = dstat, aes(x = {{col_group}}, y = mean),
                           alpha = 1, color = 'red', size = 4) + 
                scale_x_continuous(titolx, limits = limx)+
                scale_y_continuous(titoly,expand = c(0,0), limits = limy)+
                ggtitle(titol)+
                theme_bw() + 
                {if(redblue)scale_fill_gradient2(name = titol_fill, 
                                low="#0505ab",
                                high="#8a0000", 
                                mid="white", midpoint = midpoint, 
                                limits = limits_fill,
                                na.value = 'grey70')}+
                {if(!redblue)scale_fill_gradientn(name = titol_fill,
                                                colours = pal(ncolors),
                                                na.value = 'transparent')}+
                theme(plot.title = element_text(face="plain", size=size.title, hjust=0.5, color='black'),
                plot.margin = unit(c(0.5,0.5,0.5,0.5), unit = 'cm'),
                plot.subtitle = element_text(size = floor(size.title), hjust=0.5, color='black'),
                axis.title.x = element_text(size=size.title, hjust=0.5, color='black'),
                axis.title.y = element_text(size=size.title, hjust=0.5, color='black'),
                axis.text.y = element_text(size=size.text, color='black'),
                axis.text.x = element_text(size=size.text, color='black',  hjust=0),
                legend.position = 'bottom',
                legend.direction = 'horizontal', 
                legend.key.width = unit(legend.key.width,'cm'),
                legend.text = element_text(size=size.text, color='black'),
                legend.title = element_text(size=size.text,  color='black'),
                panel.grid.major = element_line(colour = "gray80", linewidth = 0.75))
    return(grafic)

}




print_boxplot_xdates <- function(dstat, col_group, col_fill,
                                   limy = NULL, limx = NULL, 
                                   titolx = 't', titoly = 'Δt2m', titol = NULL, 
                                   titol_fill = NULL, redblue = F, alpha = 0.25,
                                   limits_fill, size.text = 30,midpoint = midpoint,
                                   size.title = 30, legend.key.width = 3){

    library(rlang) ## as_name
    str_col_fill <- as_name(ensym(col_fill))
    ncolors <- 200
    if  (is.null(titol_fill)){
        titol_fill <- str_col_fill
        }
  

    grafic <- ggplot() + 
                geom_boxplot(stat = "identity", 
                             data = dstat,
                             aes(x = {{col_group}}, ymin = P05, ymax = P95, 
                                 lower = P25,  upper = P75,  middle = median, 
                                 group = {{col_group}}, fill = {{col_fill}}),
                             color = 'black', 
                             alpha = alpha) + 
                geom_errorbar(data = dstat, 
                              aes(x = {{col_group}}, ymin = CI1, ymax = CI2), 
                              alpha = 1, color = 'red', size = 1) + 
                geom_point(data = dstat, aes(x = {{col_group}}, y = mean),
                           alpha = 1, color = 'red', size = 4) + 
                geom_hline(yintercept = 0, color = 'green', linewidth = 2)+
                scale_x_date(titolx, limits = limx, date_breaks = '1 week', date_minor_breaks = '1 day', date_labels = "%d-%b")+
                scale_y_continuous(titoly,expand = c(0,0), limits = limy)+
                ggtitle(titol)+
                theme_bw() + 
                {if(redblue)scale_fill_gradient2(name = titol_fill, 
                                low="#0505ab",
                                high="#8a0000", 
                                mid="white", midpoint = midpoint, 
                                limits = limits_fill,
                                na.value = 'grey70')}+
                {if(!redblue)scale_fill_gradientn(name = titol_fill,
                                                colours = pal(ncolors),
                                                na.value = 'transparent')}+
                theme(plot.title = element_text(face="plain", size=size.title, hjust=0.5, color='black'),
                plot.margin = unit(rep(0.5,4), unit = 'cm'),
                plot.subtitle = element_text(size = floor(size.title), hjust=0.5, color='black'),
                axis.title.x = element_text(size=size.title, hjust=0.5, color='black'),
                axis.title.y = element_text(size=size.title, hjust=0.5, color='black'),
                axis.text.y = element_text(size=size.text, color='black'),
                axis.text.x = element_text(size=size.text, color='black',  hjust=0),
                legend.position = 'right',
                legend.direction = 'vertical', 
                legend.key.width = unit(2,'cm'),
                legend.key.height = unit(15,'cm'),
                legend.text = element_text(size=size.text, color='black'),
                legend.title = element_text(size=size.text,  color='black'),
                panel.grid.minor = element_line(colour = "gray80", linewidth = 1.5), 
                panel.grid.major = element_line(colour = "gray80", linewidth = 1.5))
    return(grafic)

}


print_boxplot <- function(dstat, col_group, col_fill,
                                   limy = NULL, limx = NULL, 
                                   titolx = 't', titoly = 'Δt2m', titol = NULL, 
                                   titol_fill = NULL, redblue = F, alpha = 0.25,
                                   limits_fill, size.text = 30,midpoint = midpoint,
                                   size.title = 30, legend.key.width = 2, legend.key.height=15){

    library(rlang) ## as_name
    str_col_fill <- as_name(ensym(col_fill))
    ncolors <- 200
    if  (is.null(titol_fill)){
        titol_fill <- str_col_fill
        }
  

    grafic <- ggplot() + 
                geom_boxplot(stat = "identity", 
                             data = dstat,
                             aes(x = {{col_group}}, ymin = P05, ymax = P95, 
                                 lower = P25,  upper = P75,  middle = median, 
                                 group = {{col_group}}, fill = {{col_fill}}),
                             color = 'black', 
                             alpha = alpha) + 
                geom_errorbar(data = dstat, 
                              aes(x = {{col_group}}, ymin = CI1, ymax = CI2), 
                              alpha = 1, color = 'red', size = 1) + 
                geom_point(data = dstat, aes(x = {{col_group}}, y = mean),
                           alpha = 1, color = 'red', size = 4) + 
                geom_hline(yintercept = 0, color = 'green', linewidth = 2)+
                scale_y_continuous(titoly,expand = c(0,0), limits = limy)+
                ggtitle(titol)+
                theme_bw() + 
                {if(redblue)scale_fill_gradient2(name = titol_fill, 
                                low="#0505ab",
                                high="#8a0000", 
                                mid="white", midpoint = midpoint, 
                                limits = limits_fill,
                                na.value = 'grey70')}+
                {if(!redblue)scale_fill_gradientn(name = titol_fill,
                                                colours = pal(ncolors),
                                                na.value = 'transparent')}+
                theme(plot.title = element_text(face="plain", size=size.title, hjust=0.5, color='black'),
                plot.margin = unit(rep(0.5,4), unit = 'cm'),
                plot.subtitle = element_text(size = floor(size.title), hjust=0.5, color='black'),
                axis.title.x = element_text(size=size.title, hjust=0.5, color='black'),
                axis.title.y = element_text(size=size.title, hjust=0.5, color='black'),
                axis.text.y = element_text(size=size.text, color='black'),
                axis.text.x = element_text(size=size.text, color='black',  hjust=0),
                legend.position = 'right',
                legend.direction = 'vertical', 
                legend.key.width = unit(legend.key.width,'cm'),
                legend.key.height = unit(legend.key.height,'cm'),
                legend.text = element_text(size=size.text, color='black'),
                legend.title = element_text(size=size.text,  color='black'),
                panel.grid.minor = element_line(colour = "gray80", linewidth = 1.5), 
                panel.grid.major = element_line(colour = "gray80", linewidth = 1.5))
    return(grafic)

}
