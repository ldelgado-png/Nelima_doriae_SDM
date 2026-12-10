# Nelima doriae | ETAPA 24 | Proyeccion neotropical continua | Mejor candidato disponible
# Modelo: M200_proporcional_area, fc.L_rm.1 (lineal, RM = 1)
# Datos: GBIF.org (7 nov 2026), https://doi.org/10.15468/dl.vvfj7v
# Clima: WorldClim 2.1, 5 minutos; BIO1, BIO4, BIO12 y BIO15.
# NO cambia las etapas anteriores. NO reajusta modelos ni usa datos sinteticos.
# La prediccion se hace con terra::predict sobre la cuadricula nativa de WorldClim.
# Evita reconstruir un raster xyz recortado a los valores climaticos no-NA.
# Salidas: GeoTIFF de idoneidad + extrapolacion estricta, TIFF 600 dpi,
#         PNG 300 dpi, PDF vectorial (mapa con raster), manifiesto de fuentes.
# La idoneidad cloglog NO es una probabilidad de presencia/invasion.
# Abrir Nelima_doriae_SDM.Rproj en RStudio y ejecutar source(file.choose()).

local({
  VERSION_ETAPA23 <- 'NELIMA_ETAPA24_NEOTROPICO_TERRA_PREDICT_20261107'
  cat('\n', strrep('=', 64), '\n',
      VERSION_ETAPA23, '\n',
      'Proyeccion: terra::predict() | Sin reentrenar ni redescargar',
      '\n', strrep('=', 64), '\n', sep='')
  root <- normalizePath(getwd(), winslash = '/', mustWork = TRUE)
  if (!file.exists(file.path(root, 'config.R')))
    stop('Primero abra Nelima_doriae_SDM.Rproj en RStudio.')
  for (p in c('terra', 'ENMeval', 'maxnet'))
    if (!requireNamespace(p, quietly = TRUE))
      stop('Falta paquete ', p, ': install.packages("', p, '")')
  if (utils::packageVersion('ENMeval') < '2.0.5' ||
      utils::packageVersion('ENMeval') >= '3.0.0')
    stop('Requiere ENMeval 2.0.5-2.x, como en etapa 19.')

  design <- 'M200_proporcional_area'
  model_id <- 'fc.L_rm.1'
  preds <- c('bio1', 'bio4', 'bio12', 'bio15')
  regs <- c('Europa', 'Argentina', 'Colombia')
  blue <- grDevices::colorRampPalette(c(
    '#F7FBFF', '#DEEBF7', '#C6DBEF', '#9ECAE1', '#6BAED6',
    '#4292C6', '#2171B5', '#08519C', '#08306B'))(100L)
  rd <- function(p) utils::read.csv(p, check.names = FALSE,
                        stringsAsFactors = FALSE, fileEncoding = 'UTF-8')
  md5 <- function(p) unname(tools::md5sum(p))
  result_root <- file.path(root, 'results')
  if (!dir.exists(result_root)) stop('No existe el directorio results.')
  candidates <- function(prefix) {
    paths <- list.dirs(result_root, recursive = FALSE, full.names = TRUE)
    paths <- paths[grepl(paste0('^', prefix, '_[0-9]{8}_[0-9]{6}$'),
                         basename(paths))]
    if (!length(paths)) return(character())
    paths[order(file.info(paths)$mtime, decreasing = TRUE)]
  }
  d19s <- candidates('spatial_latitude_enmeval')
  d16s <- candidates('regional_backgrounds')
  if (!length(d19s) || !length(d16s))
    stop('Necesita las salidas LOCALES originales de etapas 16 y 19.')

  # Unir el modelo entrenado con SUS entradas originales mediante MD5.
  # Nunca inferir la correspondencia a partir del nombre de una carpeta.
  needed <- c('01_presencias_484_clima_completo_y_folds.csv',
              paste0('03_fondo_', design, '.csv'))
  d19 <- NULL; d16 <- NULL
  for (a19 in d19s) {
    obj <- file.path(a19, 'PRIVADO_MODELOS_NO_COMPARTIR',
                     paste0('ENMevaluation_', design, '.rds'))
    summary_path <- file.path(a19, paste0('diseno_', design, '_resumen.csv'))
    manpath <- file.path(a19, '04_fuentes_md5.csv')
    if (!all(file.exists(c(obj, summary_path, manpath)))) next
    man <- rd(manpath)
    if (!all(c('archivo', 'md5') %in% names(man)) ||
        anyDuplicated(man$archivo)) next
    idx <- match(needed, man$archivo)
    if (anyNA(idx)) next
    for (a16 in d16s) {
      paths <- file.path(a16, needed)
      if (all(file.exists(paths)) &&
          identical(md5(paths), as.character(man$md5[idx]))) {
        d19 <- a19; d16 <- a16
        break
      }
    }
    if (!is.null(d19)) break
  }
  if (is.null(d19))
    stop('No hay un modelo guardado M200 proporcional de etapa 19 compatible ',
         'con etapa 16 por MD5. No reentrene ni utilice otro objeto de forma automatica.')
  model_path <- file.path(d19, 'PRIVADO_MODELOS_NO_COMPARTIR',
                          paste0('ENMevaluation_', design, '.rds'))
  summary_path <- file.path(d19, paste0('diseno_', design, '_resumen.csv'))
  metrics <- rd(summary_path)
  chosen <- metrics[as.character(metrics$tune.args) == model_id, , drop = FALSE]
  if (nrow(chosen) != 1L || as.character(chosen$fc) != 'L' ||
      !isTRUE(all.equal(as.numeric(chosen$rm), 1)))
    stop('El resumen de etapa 19 no contiene el candidato esperado.')
  cat('Modelo: ', model_id, ' | ', design, '\n', sep = '')
  cat('AUC validacion: ', round(chosen$auc.val.avg, 3),
      ' | Omision media espacial: ', round(100 * chosen$or.10p.avg, 2), '%\n', sep = '')
  ev <- readRDS(model_path)
  modlist <- ENMeval::eval.models(ev)
  if (!(model_id %in% names(modlist)))
    stop('El objeto ENMevaluation no contiene ', model_id)
  mod <- modlist[[model_id]]
  if (!inherits(mod, 'maxnet'))
    stop('El objeto seleccionado no es de clase maxnet.')

  occfile <- file.path(d16, needed[1]); bgfile <- file.path(d16, needed[2])
  occ <- rd(occfile); bg <- rd(bgfile)
  required <- c('longitude', 'latitude', 'region', preds)
  if (!all(required %in% names(occ)) || !all(required %in% names(bg)) ||
      nrow(occ) != 484L || nrow(bg) != 10000L ||
      !identical(as.integer(table(factor(occ$region, levels = regs))),
                 c(450L, 23L, 11L)))
    stop('Las presencias o el fondo no corresponden a etapa 16.')
  train <- rbind(occ[, preds, drop = FALSE], bg[, preds, drop = FALSE])
  if (any(!is.finite(as.matrix(train))))
    stop('Valores climaticos de entrenamiento incompletos.')
  lower <- vapply(train, min, numeric(1))
  upper <- vapply(train, max, numeric(1))

  # WorldClim (cache local): geodata DESCOMPRIME los 19 TIFF y normalmente
  # ELIMINA el ZIP despues de completar la descarga. No exigir el ZIP.
  # Esta etapa NO descarga WorldClim y solo usa BIO1, BIO4, BIO12 y BIO15.
  wc_nums <- c(1L, 4L, 12L, 15L)
  wc_names <- paste0('wc2.1_5m_bio_', wc_nums, '.tif')
  wc_default <- file.path(root, 'data', 'raw', 'worldclim_2.1_5min_global',
                          'climate', 'wc2.1_5m')
  wc_option <- getOption('nelima.stage24_worldclim_dir', getOption('nelima.stage23_worldclim_dir', NULL))
  if (!is.null(wc_option) &&
      (length(wc_option) != 1L || !is.character(wc_option) ||
       !dir.exists(wc_option))) {
    stop('nelima.stage24_worldclim_dir debe ser una CARPETA existente ',
         'que contenga los TIFF bioclimaticos de WorldClim 2.1 a 5 minutos.')
  }

  # Si el ZIP aun existe, pero no estan los TIFF, se extraen SOLO las 4
  # capas necesarias (sin conectarse a Internet ni volver a descargar).
  wc_zip <- file.path(wc_default, 'wc2.1_5m_bio.zip')
  if (!all(file.exists(file.path(wc_default, wc_names))) &&
      file.exists(wc_zip)) {
    entries <- utils::unzip(wc_zip, list = TRUE)$Name
    match_entry <- match(wc_names, basename(entries))
    if (all(!is.na(match_entry))) {
      dir.create(wc_default, recursive = TRUE, showWarnings = FALSE)
      utils::unzip(wc_zip, files = entries[match_entry], exdir = wc_default,
                   junkpaths = TRUE, overwrite = FALSE)
    }
  }

  # Buscar tambien los TIFF si se movio la cache a otra subcarpeta de data/.
  wc_candidates <- c(if (!is.null(wc_option)) wc_option, wc_default)
  data_dir <- file.path(root, 'data')
  if (dir.exists(data_dir)) {
    first_layers <- list.files(data_dir,
      pattern = '^wc2[.]1_5m_bio_1[.]tif$',
      recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
    wc_candidates <- c(wc_candidates, dirname(first_layers))
  }
  wc_candidates <- unique(wc_candidates)
  valid_dir <- vapply(wc_candidates, function(d) {
    all(file.exists(file.path(d, wc_names))) &&
      all(file.info(file.path(d, wc_names))$size > 0)
  }, logical(1))
  if (!any(valid_dir)) {
    stop('No se encontraron los cuatro TIFF WorldClim 2.1 de 5 minutos ',
         '(BIO1/BIO4/BIO12/BIO15) dentro de data/. Se esperaba: ', wc_default,
         '. Busque wc2.1_5m_bio_1.tif en su equipo y especifique su carpeta ',
         'con options(nelima.stage24_worldclim_dir = ',
         '"C:/ruta/a/la/carpeta/wc2.1_5m"). ',
         'NO se descargo ningun archivo.')
  }
  wc_used <- wc_candidates[which(valid_dir)[1L]]
  wc_files <- file.path(wc_used, wc_names)
  message('WorldClim existente identificado: ', normalizePath(wc_used, winslash='/'))
  climate <- terra::rast(wc_files)
  if (terra::nlyr(climate) != 4L ||
      any(abs(terra::res(climate) - 1/12) > 1e-6))
    stop('Los TIFF no corresponden a cuatro capas globales a 5 minutos.')
  names(climate) <- preds
  if (!terra::is.lonlat(climate))
    stop('Se esperaba un raster geografico lon/lat de WorldClim.')
  # Este control, mas la coincidencia ambiental con 35 presencias (abajo),
  # evita mezclar accidentalmente otras fuentes o una resolucion distinta.
  if (terra::xmin(climate) > -80 || terra::xmax(climate) < 40 ||
      terra::ymin(climate) > -55 || terra::ymax(climate) < 60)
    stop('Los TIFF disponibles no presentan cobertura global suficiente.')

  # Auditoria contra las extracciones climaticas reales de etapa 16.
  chosen_idx <- unique(as.integer(round(seq(1, nrow(occ), length.out = 35L))))
  clim_test <- terra::extract(climate,
                as.matrix(occ[chosen_idx, c('longitude', 'latitude'), drop=FALSE]))
  if (!all(preds %in% names(clim_test)))
    stop('terra::extract devolvio predictores inesperados.')
  ref <- as.matrix(occ[chosen_idx, preds, drop=FALSE])
  got <- as.matrix(clim_test[, preds, drop=FALSE])
  tolerance <- pmax(0.0001, 0.00001 * abs(ref))
  if (anyNA(got) || any(abs(got - ref) > tolerance))
    stop('WorldClim no coincide con las muestras climaticas del entrenamiento. ',
         'Revise cache/orden de capas antes de proyectar.')


  # ETAPA 24: proyeccion CONTINUA al Neotropico, no 3 mapas de calibracion.
  # Region de visualizacion aproximada: sur de Norteamerica, America Central,
  # Caribe y Sudamerica hasta Tierra del Fuego. Esto NO es un poligono
  # biogeografico de Olson et al. (2001); ver mascara opcional mas abajo.
  bbox <- terra::ext(-118, -33, -57, 33)
  out <- file.path(result_root, paste0('neotropico_joint_M200_L_RM1_',
                                      format(Sys.time(), '%Y%m%d_%H%M%S')))
  if (dir.exists(out)) stop('La carpeta de salida ya existe: ', out)
  dir.create(out, recursive=TRUE, showWarnings=FALSE)
  cat('Area de proyeccion: longitud -118 a -33; latitud -57 a 33.\n')
  cat('No equivale al limite formal del reino Neotropical.\n')

  x <- terra::crop(climate, bbox, snap='out')
  if (terra::ncell(x) < 10000 ||
      !identical(names(x), preds) ||
      !isTRUE(terra::compareGeom(x[[1]], x[[4]], stopOnError=FALSE))) {
    stop('Geometria o capas del recorte neotropical incompatibles.')
  }

  # OPCIONAL: mascara biogeografica proporcionada por el investigador.
  # Debe representar el reino Neotropical, NO una mascara de tres paises.
  # Ejemplo: options(nelima.stage24_realm_mask='C:/ruta/neotropical_realm.gpkg')
  realm_mask_path <- getOption('nelima.stage24_realm_mask', NULL)
  mask_used <- FALSE
  if (!is.null(realm_mask_path)) {
    if (length(realm_mask_path) != 1L || !is.character(realm_mask_path) ||
        !file.exists(realm_mask_path))
      stop('nelima.stage24_realm_mask debe indicar un archivo de mascara existente.')
    if (grepl('[.](tif|tiff)$', realm_mask_path, ignore.case=TRUE)) {
      realm <- terra::rast(realm_mask_path)
      if (terra::nlyr(realm) != 1L) stop('Mascara raster debe tener una capa.')
      # La mascara se alinea al raster objetivo, vecino mas cercano.
      realm <- terra::project(realm, x[[1]], method='near')
      realm <- terra::ifel(!is.na(realm) & realm > 0, 1, NA)
      x <- terra::mask(x, realm)
    } else {
      realm <- terra::vect(realm_mask_path)
      if (!isTRUE(terra::same.crs(realm, x)))
        realm <- terra::project(realm, terra::crs(x))
      x <- terra::mask(x, realm, touches=TRUE)
    }
    mask_used <- TRUE
    message('Se aplico la mascara neotropical suministrada: ', realm_mask_path)
  } else {
    message('Sin mascara de reino: se utiliza la envolvente geografica ',
            'indicada y NA oceanicos de WorldClim.')
  }
  valid_climate <- !is.na(x[[1]]) & !is.na(x[[2]]) &
                   !is.na(x[[3]]) & !is.na(x[[4]])
  n_available <- as.numeric(terra::global(valid_climate, 'sum', na.rm=TRUE)[1,1])
  if (!is.finite(n_available) || n_available < 50000)
    stop('Muy pocas celdas validas en la proyeccion: ', n_available)

  pred_fun <- function(model, data) {
    pp <- stats::predict(model, newdata=as.data.frame(data),
                         type='cloglog', clamp=TRUE)
    as.numeric(pp)
  }
  suit_file <- file.path(out, 'IDONEIDAD_Neotropico_M200_proporcional_L_RM1.tif')
  message('Proyectando datos reales a todo el Neotropico...')
  suit <- terra::predict(x, mod, fun=pred_fun, na.rm=TRUE,
                         filename=suit_file, overwrite=FALSE,
                         wopt=list(gdal='COMPRESS=LZW', datatype='FLT4S'))
  names(suit) <- 'suitability_cloglog_clamped'
  geom_ok <- isTRUE(terra::compareGeom(suit, x[[1]],
                crs=TRUE, ext=TRUE, rowcol=TRUE, res=TRUE,
                stopOnError=FALSE)) && terra::nlyr(suit) == 1L
  if (!geom_ok) {
    writeLines(c(paste('clima_extension:', paste(as.vector(terra::ext(x)),collapse=',')),
                 paste('pred_extension:',paste(as.vector(terra::ext(suit)),collapse=',')),
                 paste('clima_resolucion:', paste(terra::res(x),collapse=',')),
                 paste('pred_resolucion:', paste(terra::res(suit),collapse=','))),
               file.path(out, 'DIAGNOSTICO_GEOMETRIA_Neotropico.txt'))
    stop('Geometria neotropical inesperada; ver diagnostico de salida.')
  }

  # Prueba reproducible: todas las 34 celdas sudamericanas de calibracion,
  # sin escribir las coordenadas ni los ID a la carpeta de resultados.
  sa <- occ[occ$region %in% c('Argentina','Colombia'), ,drop=FALSE]
  xy <- as.matrix(sa[, c('longitude','latitude'),drop=FALSE])
  pp <- terra::extract(suit,xy)
  env <- terra::extract(x,xy)
  if (nrow(pp)!=nrow(sa) || nrow(env)!=nrow(sa) ||
      anyNA(pp[[1]]) || anyNA(env[, preds,drop=FALSE]))
    stop('No se pudo verificar la prediccion en las presencias sudamericanas.')
  direct <- stats::predict(mod, newdata=env[,preds,drop=FALSE],
                           type='cloglog', clamp=TRUE)
  max_diff <- max(abs(as.numeric(pp[[1]]) - as.numeric(direct)))
  if (!is.finite(max_diff) || max_diff > 1e-5)
    stop('La prediccion geografica no coincide con maxnet: ', max_diff)

  smm <- terra::global(suit,c('min','max'),na.rm=TRUE)
  smin <- as.numeric(smm[1,'min']); smax <- as.numeric(smm[1,'max'])
  if (!is.finite(smin) || !is.finite(smax) ||
      smin < -1e-7 || smax > 1+1e-7)
    stop('Idoneidad fuera del intervalo [0,1] o sin valores.')

  # Extrapolacion ESTRICTA univariada, NO MESS ni MOP.
  out_flag <- terra::ifel(x[[1]] < lower[1] | x[[1]] > upper[1], 1, 0)
  for (j in seq.int(2L, length(preds))) {
    bad <- terra::ifel(x[[j]] < lower[j] | x[[j]] > upper[j], 1, 0)
    out_flag <- terra::ifel(out_flag == 1 | bad == 1, 1, 0)
  }
  out_flag <- terra::mask(out_flag, suit)
  names(out_flag) <- 'outside_training_univariate_envelope'
  out_file <- file.path(out,'EXTRAPOLACION_ESTRICTA_Neotropico_M200_L_RM1.tif')
  terra::writeRaster(out_flag,out_file,overwrite=FALSE,
                     wopt=list(gdal='COMPRESS=LZW',datatype='INT1U'))
  valid_n <- as.numeric(terra::global(!is.na(suit),'sum',na.rm=TRUE)[1,1])
  novel_n <- as.numeric(terra::global(out_flag,'sum',na.rm=TRUE)[1,1])
  fraction_novel <- novel_n/valid_n
  message('Prediccion completada. Celdas validas: ', valid_n,
          '; fraccion extrapolacion estricta: ', round(fraction_novel,4),
          '; diferencia maxima predict.maxnet: ',max_diff)

  # Cartografia: la trama esta en el Neotropico CONTINUO, no en tres paises.
  # type='continuous' y legend=FALSE evitan docenas de clases de 0.01.
  draw_raster <- function(r, panel, isbinary=FALSE) {
    pal <- if (isbinary) c('#E0EFF6','#123B65') else blue
    terra::plot(r, col=pal, type='continuous', range=c(0,1),
                legend=FALSE, axes=TRUE, colNA='white',
                mar=c(2.8,3.1,2.2,0.55), maxcell=900000,
                smooth=FALSE, box=TRUE)
    if (requireNamespace('maps', quietly=TRUE)) {
      maps::map('world', add=TRUE, xlim=c(-118,-33), ylim=c(-57,33),
                col='#677989', lwd=0.40)
    }
    graphics::title(panel, cex.main=0.96, font.main=2, line=0.65)
  }
  draw_legend <- function() {
    graphics::par(mar=c(0.15,0.25,0.2,0.25))
    graphics::plot.new()
    graphics::plot.window(xlim=c(0,1),ylim=c(0,1))
    graphics::text(0.08,0.83,'Climatic suitability (cloglog)',adj=0,
                   cex=0.89,font=2,col='#203447')
    ii <- seq(0,1,length.out=101)
    for (i in seq_len(100L))
      graphics::rect(0.08+0.44*ii[i],0.41,
                     0.08+0.44*ii[i+1],0.58,
                     col=blue[i], border=NA)
    for (v in seq(0,1,by=0.2))
      graphics::text(0.08+0.44*v,0.23,sprintf('%.1f',v),
                     cex=0.76,col='#203447')
    graphics::text(0.62,0.83,'Univariate extrapolation',adj=0,
                   cex=0.89,font=2,col='#203447')
    graphics::rect(0.62,0.44,0.65,0.60,col='#E0EFF6',border='#8CA8BD')
    graphics::text(0.66,0.52,'Inside training envelope',adj=0,
                   cex=0.73,col='#203447')
    graphics::rect(0.62,0.18,0.65,0.34,col='#123B65',border='#123B65')
    graphics::text(0.66,0.26,'Outside training envelope',adj=0,
                   cex=0.73,col='#203447')
  }
  draw_double <- function() {
    graphics::layout(matrix(c(1,2,3,3),2,2,byrow=TRUE),
                     heights=c(8.8,1.15),widths=c(1,1))
    graphics::par(oma=c(0.4,0.2,1.9,0.2),bg='white',fg='#203447')
    draw_raster(suit,'A. Predicted climatic suitability')
    draw_raster(out_flag,'B. Environmental extrapolation',TRUE)
    draw_legend()
    graphics::mtext(expression(italic('Nelima doriae')*' | Neotropical projection'),
                    outer=TRUE,side=3,line=0.45,cex=1.15)
  }
  draw_single <- function() {
    graphics::layout(matrix(c(1,2),2,1),heights=c(9,1.2))
    graphics::par(oma=c(0.4,0.2,1.7,0.2),bg='white',fg='#203447')
    draw_raster(suit,'Predicted climatic suitability')
    graphics::par(mar=c(0.15,0.25,0.2,0.25))
    graphics::plot.new(); graphics::plot.window(xlim=c(0,1),ylim=c(0,1))
    graphics::text(0.22,0.85,'Climatic suitability (cloglog)',adj=0,
                   cex=0.9,font=2)
    ii <- seq(0,1,length.out=101)
    for (i in seq_len(100L))
      graphics::rect(0.22+0.56*ii[i],0.42,
                     0.22+0.56*ii[i+1],0.62,
                     col=blue[i],border=NA)
    for (v in seq(0,1,by=0.2))
      graphics::text(0.22+0.56*v,0.23,sprintf('%.1f',v),cex=0.8)
    graphics::mtext(expression(italic('Nelima doriae')*' | Neotropical projection'),
                    outer=TRUE,side=3,line=0.45,cex=1.15)
  }
  # La proyeccion neotropical completa SI se genera con los datos del modelo.
  # No son visualizaciones sinteticas: png/tiff/pdf son solo maquetacion.
  pngfile <- file.path(out,'FIGURA_Nelima_NEOTROPICO_dos_paneles_300dpi.png')
  tiff_file <- file.path(out,'FIGURA_Nelima_NEOTROPICO_dos_paneles_600dpi.tif')
  pdf_file <- file.path(out,'FIGURA_Nelima_NEOTROPICO_dos_paneles.pdf')
  single_file <- file.path(out,'FIGURA_Nelima_NEOTROPICO_idoneidad_azul_300dpi.png')
  single_tiff <- file.path(out,'FIGURA_Nelima_NEOTROPICO_idoneidad_azul_600dpi.tif')
  grDevices::png(pngfile,width=4800,height=2850,res=300,bg='white')
  tryCatch(draw_double(),finally=grDevices::dev.off())
  grDevices::tiff(tiff_file,width=7800,height=4600,res=600,
                  compression='lzw',bg='white')
  tryCatch(draw_double(),finally=grDevices::dev.off())
  grDevices::pdf(pdf_file,width=13,height=7.67,onefile=FALSE,
                 useDingbats=FALSE,bg='white')
  tryCatch(draw_double(),finally=grDevices::dev.off())
  grDevices::png(single_file,width=3300,height=3500,res=300,bg='white')
  tryCatch(draw_single(),finally=grDevices::dev.off())
  grDevices::tiff(single_tiff,width=6000,height=6360,res=600,
                  compression='lzw',bg='white')
  tryCatch(draw_single(),finally=grDevices::dev.off())

  report <- data.frame(
    model='fc.L_rm.1', background='M200_proporcional_area',
    GBIF_DOI='10.15468/dl.vvfj7v',
    n_cells_valid=valid_n, suitability_min=smin, suitability_max=smax,
    n_cells_outside_univariate_envelope=novel_n,
    fraction_cells_outside_univariate_envelope=fraction_novel,
    max_abs_test_difference=max_diff,
    neotropical_polygon_mask_applied=mask_used,
    xmin=-118,xmax=-33,ymin=-57,ymax=33,
    spatial_validation_mean_omission=as.numeric(chosen$or.10p.avg),
    stringsAsFactors=FALSE)
  utils::write.csv(report,file.path(out,'01_control_proyeccion_neotropico.csv'),
                   row.names=FALSE,fileEncoding='UTF-8')
  inp <- c(model_path, summary_path, occfile, bgfile, wc_files)
  utils::write.csv(data.frame(
    file=c('modelo_enmeval_local.rds','resumen_modelos_etapa19.csv',
           'presencias_484.csv','fondo_M200_proporcional.csv', wc_names),
    md5=md5(inp)),file.path(out,'02_procedencia_md5.csv'),
    row.names=FALSE,fileEncoding='UTF-8')
  writeLines(c(
    'Nelima doriae: PROYECCION AL NEOTROPICO, no mapas de areas de entrenamiento.',
    'GBIF.org (7 noviembre 2026): https://doi.org/10.15468/dl.vvfj7v',
    paste('Version:',VERSION_ETAPA23),
    'Modelo candidato: M200 proporcional, L/RM1 (fc.L_rm.1).',
    'Entrenamiento: Europa + Argentina + Colombia, 484 celdas completas.',
    'Raster neotropical: aprox. longitud -118 a -33; latitud -57 a 33.',
    paste('Mascara biogeografica especifica aplicada:',mask_used),
    'Este recorte rectangular NO es un limite formal del reino Neotropical.',
    'Oceanos son NA donde WorldClim no tiene datos climaticos.',
    'Los registros sudamericanos ya participaron en la calibracion.',
    'El mapa no constituye validacion independiente en Sudamerica.',
    'WorldClim 2.1, 5 minutos, BIO1, BIO4, BIO12, BIO15.',
    'Prediccion terra::predict con maxnet, cloglog, clamping TRUE.',
    'Predicciones con geometria nativa conservada y verificacion predict.maxnet.',
    'Panel A: idoneidad relativa, NO probabilidad de presencia o invasion.',
    'Panel B: fuera/dentro de rango univariado de presencia+fondo.',
    'El panel B NO es MESS ni MOP ni evalua analogia climatica multivariada.',
    'Zonas con extrapolacion requieren interpretacion cautelosa.',
    'M200 L/RM1 es candidato; omision media espacial >10%, no definitivo.',
    'Ningun archivo de salida exporta coordenadas de ocurrencia.',
    'Modelos previos y fuentes no se sobrescribieron.'),
    file.path(out,'LEEME_interpretacion_y_limitaciones.txt'))
  writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
  cat('\nETAPA 24 COMPLETADA: PROYECCION NEOTROPICAL\n')
  print(report,row.names=FALSE)
  cat('Raster de idoneidad: ', suit_file, '\n', sep='')
  cat('PNG dos paneles: ',pngfile,'\n',sep='')
  cat('TIFF dos paneles: ',tiff_file,'\n',sep='')
  cat('PNG mapa principal: ',single_file,'\n',sep='')
  cat('No se ajustaron modelos ni se volvieron a descargar datos.\n')
})