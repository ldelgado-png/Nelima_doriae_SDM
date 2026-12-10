# Nelima doriae | ETAPA 26 | Revision cartografica azul a partir de la etapa 25
# VERSION: NELIMA_ETAPA26_SOLO_FIGURA_20261107
# No reajusta, NO recalcula MESS, NO descarga ningun archivo.
# Invierte el color del signo MESS para destacar los ambientes novedosos.
# A: idoneidad alta = azul oscuro; B: MESS negativo = azul oscuro.
# Abrir Nelima_doriae_SDM.Rproj y ejecutar source(file.choose()).

local({
  cat('\n', strrep('=', 62), '\n',
      'NELIMA_ETAPA26_SOLO_FIGURA_20261107\n',
      'Reutiliza los GeoTIFF reales de etapa 25. NO recalcula MESS.\n',
      strrep('=', 62), '\n', sep='')
  root <- normalizePath(getwd(), winslash='/', mustWork=TRUE)
  if (!file.exists(file.path(root,'config.R')))
    stop('Abra Nelima_doriae_SDM.Rproj antes de ejecutar este archivo.')
  if (!requireNamespace('terra', quietly=TRUE))
    stop('Falta terra: install.packages("terra")')

  outputs <- list.dirs(file.path(root, 'results'), recursive=FALSE, full.names=TRUE)
  outputs <- outputs[grepl('^neotropico_MESS_M200_L_RM1_[0-9]{8}_[0-9]{6}$',
                           basename(outputs))]
  if (!length(outputs)) stop('No se encontro la carpeta de resultados de etapa 25.')
  outputs <- outputs[order(file.info(outputs)$mtime, decreasing=TRUE)]
  preferred <- getOption('nelima.stage26_stage25_dir', NULL)
  if (!is.null(preferred)) {
    if (!dir.exists(preferred)) stop('La ruta indicada en nelima.stage26_stage25_dir no existe.')
    outputs <- c(preferred, setdiff(outputs, preferred))
  }
  required <- c('IDONEIDAD_Neotropico_M200_proporcional_L_RM1.tif',
                'MESS_continuo_Neotropico_M200_proporcional_L_RM1.tif',
                'MESS_sign_Neotropico_M200_proporcional_L_RM1.tif')
  matching <- vapply(outputs, function(d) all(file.exists(file.path(d,required))), logical(1))
  if (!any(matching)) stop('Falta algun GeoTIFF de etapa 25: ', paste(required, collapse=', '))
  src <- outputs[which(matching)[1L]]
  cat('Fuente: ', normalizePath(src, winslash='/'), '\n', sep='')

  suit <- terra::rast(file.path(src, required[1]))
  mess <- terra::rast(file.path(src, required[2]))
  sign <- terra::rast(file.path(src, required[3]))
  if (any(vapply(list(suit, mess, sign), terra::nlyr, integer(1)) != 1L))
    stop('Cada GeoTIFF debe tener una unica banda.')
  if (!isTRUE(terra::compareGeom(suit, mess, sign, stopOnError=FALSE)))
    stop('Las geometrias de idoneidad, MESS continuo y signo no coinciden.')
  if (!terra::is.lonlat(suit)) stop('Se esperaba un raster geografico lon/lat.')

  valid_n <- as.numeric(terra::global(!is.na(suit), 'sum', na.rm=TRUE)[1,1])
  mess_valid <- as.numeric(terra::global(!is.na(mess), 'sum', na.rm=TRUE)[1,1])
  sign_valid <- as.numeric(terra::global(!is.na(sign), 'sum', na.rm=TRUE)[1,1])
  novel_n <- as.numeric(terra::global(terra::ifel(mess < 0, 1, 0), 'sum', na.rm=TRUE)[1,1])
  novel_from_sign <- as.numeric(terra::global(terra::ifel(sign == 0, 1, 0), 'sum', na.rm=TRUE)[1,1])
  n_nonnovel <- as.numeric(terra::global(terra::ifel(sign == 1, 1, 0), 'sum', na.rm=TRUE)[1,1])
  if (!identical(valid_n, mess_valid) || !identical(valid_n, sign_valid) ||
      !identical(novel_n, novel_from_sign) ||
      !identical(novel_n + n_nonnovel, valid_n))
    stop('Los GeoTIFF no concuerdan en celdas validas o signo de MESS. No se dibuja.')
  cr <- terra::global(suit, c('min', 'max'), na.rm=TRUE)
  if (as.numeric(cr[1,1]) < -1e-5 || as.numeric(cr[1,2]) > 1.00001)
    stop('La prediccion de idoneidad no esta dentro del intervalo [0,1].')
  p <- novel_n / valid_n
  cat('Celdas: ', valid_n, ' | MESS < 0: ', novel_n,
      ' (', sprintf('%.2f',100*p), '%)\n', sep='')

  out <- file.path(root, 'results', paste0('neotropico_MESS_figura_azul_',
                                          format(Sys.time(), '%Y%m%d_%H%M%S')))
  if (dir.exists(out)) stop('La carpeta de salida ya existe.')
  dir.create(out, recursive=TRUE)

  blue <- grDevices::colorRampPalette(c('#F7FBFF','#DEEBF7','#C6DBEF',
    '#9ECAE1','#6BAED6','#4292C6','#2171B5','#08519C','#08306B'))(100L)
  # El raster de etapa 25 codifica 0=MESS<0; 1=MESS>=0.
  novel_color <- '#123F70'
  analog_color <- '#DDECF5'
  text_color <- '#263747'

  draw_map <- function(r, binary=FALSE) {
    terra::plot(r,
      col=if (binary) c(novel_color, analog_color) else blue,
      type=if (binary) 'classes' else 'continuous',
      levels=if (binary) cbind(c(0,1), c('MESS < 0','MESS >= 0')) else NULL,
      range=c(0,1), legend=FALSE, axes=TRUE,
      colNA='white', mar=c(3.1,3.4,3.9,0.65),
      maxcell=900000, smooth=FALSE, box=TRUE)
    if (requireNamespace('maps', quietly=TRUE)) {
      maps::map('world', add=TRUE, xlim=c(-118,-33), ylim=c(-57,33),
                col='#6A8293', lwd=0.4)
    }
    graphics::title(main=if (binary) 'B. Environmental novelty'
                    else 'A. Predicted climatic suitability',
                    line=1.5, cex.main=1.0, font.main=2, col.main=text_color)
  }

  legend_base <- function() {
    graphics::par(mar=c(0.2,1.5,0.15,1.5))
    graphics::plot.new()
    graphics::plot.window(xlim=c(0,1), ylim=c(0,1))
  }
  legend_left <- function() {
    legend_base()
    graphics::text(0.04,0.83,'Climatic suitability (cloglog)',
                   cex=0.95, font=2, adj=0, col=text_color)
    edges <- seq(0,1,length.out=101)
    for (i in seq_len(100L))
      graphics::rect(0.04+0.92*edges[i],0.42,
                     0.04+0.92*edges[i+1L],0.60,
                     col=blue[i], border=NA)
    for (v in seq(0,1,by=0.25))
      graphics::text(0.04+0.92*v,0.20,sprintf('%.2f',v),
                     cex=0.77,col=text_color)
  }
  legend_right <- function() {
    legend_base()
    graphics::text(0.04,0.83,'Environmental novelty (MESS sign)',
                   cex=0.95, font=2, adj=0, col=text_color)
    graphics::rect(0.04,0.43,0.09,0.64,col=novel_color,border=novel_color)
    graphics::text(0.11,0.535,'MESS < 0: outside sampled range',
                   adj=0,cex=0.77,col=text_color)
    graphics::rect(0.04,0.14,0.09,0.35,col=analog_color,border='#9EBACC')
    graphics::text(0.11,0.245,'MESS >= 0: within univariate ranges',
                   adj=0,cex=0.77,col=text_color)
  }

  render <- function() {
    oldpar <- graphics::par(no.readonly=TRUE)
    on.exit(try(graphics::par(oldpar),silent=TRUE), add=TRUE)
    graphics::layout(matrix(c(1,2,3,4),nrow=2,byrow=TRUE),
                     heights=c(8.6,1.25),widths=c(1,1))
    graphics::par(oma=c(0.25,0.25,0.3,0.25),bg='white',fg=text_color)
    draw_map(suit)
    draw_map(sign,TRUE)
    legend_left()
    legend_right()
  }

  png_path <- file.path(out,'FIGURA_Nelima_NEOTROPICO_MESS_AZUL_EDITORIAL_300dpi.png')
  pdf_path <- file.path(out,'FIGURA_Nelima_NEOTROPICO_MESS_AZUL_EDITORIAL.pdf')
  tiff_path <- file.path(out,'FIGURA_Nelima_NEOTROPICO_MESS_AZUL_EDITORIAL_600dpi.tif')
  grDevices::png(png_path, width=4800,height=2850,res=300,bg='white')
  tryCatch(render(), finally=grDevices::dev.off())
  grDevices::pdf(pdf_path,width=12.8,height=7.6,onefile=FALSE,
                 useDingbats=FALSE,bg='white')
  tryCatch(render(), finally=grDevices::dev.off())

  # Evitar que problemas de escritura TIFF invaliden los PNG/PDF ya generados.
  tryCatch({
    if (requireNamespace('ragg',quietly=TRUE)) {
      ragg::agg_tiff(tiff_path,width=10,height=5.94,units='in',res=600,
                     compression='lzw',background='white')
    } else {
      grDevices::tiff(tiff_path,width=6000,height=3564,res=600,
                       compression='lzw',bg='white')
    }
    tryCatch(render(),finally=grDevices::dev.off())
  }, warning=function(w) {
    message('Aviso al guardar TIFF: ',conditionMessage(w),
            ' | Compruebe el archivo; el PNG y PDF estan disponibles.')
  }, error=function(e) {
    message('No fue posible guardar el TIFF: ',conditionMessage(e),
            ' | El PNG y PDF estan disponibles.')
  })

  summary <- data.frame(source_stage25=basename(src), n_cells_valid=valid_n,
    MESS_negative_cells=novel_n, fraction_MESS_negative=p,
    MESS_negative_color=novel_color, MESS_nonnegative_color=analog_color,
    model='M200_proporcional_area / fc.L_rm.1',
    GBIF_DOI='10.15468/dl.vvfj7v', stringsAsFactors=FALSE)
  utils::write.csv(summary,file.path(out,'control_figura_MESS.csv'),row.names=FALSE)
  files <- file.path(src,required)
  utils::write.csv(data.frame(input=basename(files),md5=unname(tools::md5sum(files))),
                   file.path(out,'fuentes_md5.csv'),row.names=FALSE)
  writeLines(c('Nelima doriae | Etapa 26 - solo cartografia.',
    'Reutiliza exactamente los tres GeoTIFF de etapa 25.',
    'La clase 0 corresponde a MESS < 0 y se representa en azul oscuro.',
    'La clase 1 corresponde a MESS >= 0 y se representa en azul claro.',
    'El MESS se calculo frente a presencias + 10,000 fondos de calibracion.',
    'La ventana de representacion geografica NO es un poligono formal del reino Neotropical.',
    'El modelo candidato espacial L/RM1 tiene omision media 10.52%, no es definitivo.',
    'No se modifica el modelo ni se recalcula MESS ni se exportan presencias.'),
    file.path(out,'LEEME_interpretacion.txt'))

  cat('\nETAPA 26 COMPLETADA: FIGURA AZUL ACTUALIZADA\n')
  cat('Carpeta: ',out,'\n',sep='')
  cat('PNG: ',png_path,'\n',sep='')
  cat('PDF: ',pdf_path,'\n',sep='')
  if (file.exists(tiff_path)) cat('TIFF (verificar apertura): ',tiff_path,'\n',sep='')
})