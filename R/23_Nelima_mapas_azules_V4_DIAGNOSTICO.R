# Nelima doriae | ETAPA 23 V4 | Identificador y auditoria de geometria | Mapas azules del mejor CANDIDATO disponible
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
  VERSION_ETAPA23 <- 'NELIMA_ETAPA23_V4_TERRA_PREDICT_AUDIT_20261107'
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

  # WorldClim (correccion): geodata DESCOMPRIME los 19 TIFF y normalmente
  # ELIMINA el ZIP despues de completar la descarga. No exigir el ZIP.
  # Esta etapa NO descarga WorldClim y solo usa BIO1, BIO4, BIO12 y BIO15.
  wc_nums <- c(1L, 4L, 12L, 15L)
  wc_names <- paste0('wc2.1_5m_bio_', wc_nums, '.tif')
  wc_default <- file.path(root, 'data', 'raw', 'worldclim_2.1_5min_global',
                          'climate', 'wc2.1_5m')
  wc_option <- getOption('nelima.stage23_worldclim_dir', NULL)
  if (!is.null(wc_option) &&
      (length(wc_option) != 1L || !is.character(wc_option) ||
       !dir.exists(wc_option))) {
    stop('nelima.stage23_worldclim_dir debe ser una CARPETA existente ',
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
         'con options(nelima.stage23_worldclim_dir = ',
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

  # Extensiones cartograficas; se ensanchan cuando es necesario para contener
  # todas las presencias, pero estas NO se exportan como puntos en las figuras.
  bounds <- list(Europa = c(-13, 38, 34, 65),
                 Argentina = c(-76, -52, -56, -19),
                 Colombia = c(-82, -66, -5, 15))
  expand_region <- function(region) {
    b <- bounds[[region]]
    p <- occ[occ$region == region, , drop = FALSE]
    if (!nrow(p)) stop('Region sin presencias: ', region)
    b[1] <- min(b[1], min(p$longitude) - 2)
    b[2] <- max(b[2], max(p$longitude) + 2)
    b[3] <- min(b[3], min(p$latitude) - 2)
    b[4] <- max(b[4], max(p$latitude) + 2)
    b[c(1, 3)] <- pmax(b[c(1, 3)], c(-180, -90))
    b[c(2, 4)] <- pmin(b[c(2, 4)], c(180, 90))
    terra::ext(b[1], b[2], b[3], b[4])
  }
  output <- file.path(result_root, paste0(
    'blue_maps_joint_M200_L_RM1_', format(Sys.time(), '%Y%m%d_%H%M%S')))
  if (dir.exists(output)) stop('Carpeta de resultados ya existe.')
  dir.create(output, recursive = TRUE)
  pred_files <- setNames(character(length(regs)), regs)
  novel_files <- setNames(character(length(regs)), regs)
  diag <- list()
  for (region in regs) {
    message('Proyectando con datos reales: ', region)
    x <- terra::crop(climate, expand_region(region), snap = 'out')
    if (terra::ncell(x) == 0L) stop('Region fuera del raster: ', region)
    # IMPORTANTE: ENMeval::maxnet.predictRaster() reconstruye una grilla XYZ
    # exclusivamente con celdas completas. Si hay NA en la costa o al borde,
    # la grilla reconstruida puede perder filas/columnas y cambiar su extension.
    # terra::predict() conserva exactamente la grilla original de los predictores.
    # Se usa el MISMO modelo maxnet, salida cloglog y clamping activado.
    pred_fun <- function(model, data) {
      pp <- stats::predict(model, newdata=as.data.frame(data),
                           type='cloglog', clamp=TRUE)
      as.numeric(pp)
    }
    pred <- terra::predict(x, mod, fun=pred_fun, na.rm=TRUE)
    # Diagnostico SIEMPRE guardado, tanto si la geometria coincide como si no.
    if (!inherits(pred, 'SpatRaster'))
      stop(VERSION_ETAPA23, ': terra::predict no devolvio un SpatRaster. Region: ', region)
    eval_geom <- function(...) {
      tryCatch(isTRUE(terra::compareGeom(pred, x[[1]],
        stopOnError=FALSE, ...)), error=function(e) FALSE)
    }
    checks_geom <- c(
      una_capa = (terra::nlyr(pred) == 1L),
      mismo_CRS = isTRUE(terra::same.crs(pred, x[[1]])),
      misma_extension = eval_geom(crs=FALSE, ext=TRUE, rowcol=FALSE, res=FALSE),
      mismas_dimensiones = (terra::nrow(pred) == terra::nrow(x) &&
                          terra::ncol(pred) == terra::ncol(x)),
      misma_resolucion = isTRUE(all.equal(unname(terra::res(pred)),
                                              unname(terra::res(x)), tolerance=1e-10)),
      geometria_integral = eval_geom(crs=TRUE, ext=TRUE,
                                     rowcol=TRUE, res=TRUE)
    )
    diagnostic <- c(
      paste('VERSION:', VERSION_ETAPA23),
      paste('region:', region),
      paste('ruta_modelo:', model_path),
      paste('WorldClim:', normalizePath(wc_used, winslash='/')),
      paste('terra:', as.character(utils::packageVersion('terra'))),
      paste('ENMeval:', as.character(utils::packageVersion('ENMeval'))),
      paste('capas_clima:', terra::nlyr(x)),
      paste('capas_prediccion:', terra::nlyr(pred)),
      paste('clima_filas_columnas:', terra::nrow(x), terra::ncol(x)),
      paste('pred_filas_columnas:', terra::nrow(pred), terra::ncol(pred)),
      paste('clima_extension:', paste(as.vector(terra::ext(x)), collapse=', ')),
      paste('pred_extension:', paste(as.vector(terra::ext(pred)), collapse=', ')),
      paste('clima_resolucion:', paste(terra::res(x), collapse=', ')),
      paste('pred_resolucion:', paste(terra::res(pred), collapse=', ')),
      paste(names(checks_geom), checks_geom, sep=': ')
    )
    diag_path <- file.path(output, paste0('DIAGNOSTICO_GEOMETRIA_',region,'.txt'))
    writeLines(diagnostic, diag_path)
    cat('Comprobaciones de geometria ', region, ':\n', sep='')
    print(checks_geom)
    if (!all(checks_geom)) {
      stop(VERSION_ETAPA23, ' | Geometria no confirmada en ', region,
           '. Se detiene antes de exportar el mapa. Envie el archivo: ',
           normalizePath(diag_path, winslash='/'))
    }

    # Control adicional: la prediccion raster debe reproducir directamente
    # predict.maxnet() en una muestra de presencias reales de esta region.
    p_region <- occ[occ$region == region, c('longitude','latitude'), drop=FALSE]
    sample_index <- unique(as.integer(round(seq(1L, nrow(p_region),
                                                length.out=min(10L, nrow(p_region))))))
    xy_test <- as.matrix(p_region[sample_index, , drop=FALSE])
    env_test <- terra::extract(x, xy_test)
    pred_test <- terra::extract(pred, xy_test)[[1L]]
    if (nrow(env_test) != nrow(xy_test) ||
        !all(preds %in% names(env_test)) ||
        anyNA(env_test[, preds, drop=FALSE]) || anyNA(pred_test))
      stop('No se pudieron verificar las predicciones de prueba para ', region)
    direct_test <- stats::predict(mod,
      newdata=env_test[, preds, drop=FALSE], type='cloglog', clamp=TRUE)
    delta_test <- abs(as.numeric(direct_test) - as.numeric(pred_test))
    if (length(delta_test) != nrow(xy_test) ||
        any(!is.finite(delta_test)) || any(delta_test > 1e-5))
      stop('Predicciones de prueba no coinciden con maxnet para ', region,
           ' (diferencia maxima: ', max(delta_test), ').')
    message('Geometria nativa preservada en ', region,
            '; diferencia maxima prueba predict.maxnet: ',
            format(max(delta_test), digits=4))
    rstat <- terra::global(pred, c('min', 'max'), na.rm=TRUE)
    rmin <- as.numeric(rstat[1, 'min'])
    rmax <- as.numeric(rstat[1, 'max'])
    if (!is.finite(rmin) || !is.finite(rmax) ||
        rmin < -1e-7 || rmax > 1 + 1e-7)
      stop('Prediccion fuera de [0,1] o sin celdas validas en ', region)
    names(pred) <- 'suitability_cloglog_clamped'
    pfile <- file.path(output, paste0('idoneidad_', region, '_M200_L_RM1.tif'))
    terra::writeRaster(pred, pfile, overwrite=FALSE,
                       wopt=list(gdal='COMPRESS=LZW', datatype='FLT4S'))
    pred_files[[region]] <- pfile

    # Fuera del sobre de referencia UNIVARIADO: 0=no, 1=si.
    # NO equivale a MOP, ni a similitud multivariada, ni a MESS completo.
    outside <- terra::ifel(x[[1]] < lower[1] | x[[1]] > upper[1], 1, 0)
    for (j in 2:length(preds)) {
      other <- terra::ifel(x[[j]] < lower[j] | x[[j]] > upper[j], 1, 0)
      outside <- terra::ifel(outside == 1 | other == 1, 1, 0)
    }
    names(outside) <- 'outside_training_univariate_envelope'
    ofile <- file.path(output, paste0('extrapolacion_estricta_', region, '.tif'))
    terra::writeRaster(outside, ofile, overwrite=FALSE,
                       wopt=list(gdal='COMPRESS=LZW', datatype='INT1U'))
    novel_files[[region]] <- ofile
    valid <- as.numeric(terra::global(!is.na(pred), 'sum', na.rm=TRUE)[1, 1])
    strict_count <- as.numeric(terra::global(
      terra::mask(outside, pred), 'sum', na.rm=TRUE)[1, 1])
    diag[[region]] <- data.frame(region=region, cells_valid=valid,
      prediction_method='terra::predict', max_abs_test_difference=max(delta_test),
      suitability_min=rmin, suitability_max=rmax,
      fraction_cells_outside_univariate_envelope=strict_count / valid)
    rm(pred, outside, x)
    gc(verbose=FALSE)
  }

  draw_panel <- function(region, index, show_title=TRUE) {
    r <- terra::rast(pred_files[[region]])
    title <- if (show_title) paste0(LETTERS[index], '. ', region) else region
    graphics::par(mar = c(3.4, 2.7, 3.4, 0.5))
    terra::plot(r, col=blue, breaks=seq(0,1,length.out=101L),
                axes=TRUE, plg=FALSE, main=title, cex.main=1.05,
                cex.axis=0.7, colNA='white')
    # Mapas de limites costeros disponibles solo si el paquete maps esta instalado.
    if (requireNamespace('maps', quietly=TRUE))
      maps::map('world', add=TRUE, col='#5E6E7A', lwd=0.53)
    graphics::box(col='#607382', lwd=0.8)
  }
  draw_colorbar <- function() {
    graphics::par(mar=c(3.4, 0.5, 3.4, 3.7))
    graphics::plot.new()
    graphics::plot.window(xlim=c(0,1.0), ylim=c(0,1))
    yy <- seq(0, 1, length.out=101L)
    for (i in seq_len(100L))
      graphics::rect(0.12, yy[i], 0.62, yy[i+1L],
                     col=blue[i], border=NA)
    graphics::rect(0.12, 0, 0.62, 1, border='#5C6874', lwd=0.7)
    graphics::axis(4, at=seq(0, 1, by=0.2), pos=0.62,
                   labels=format(seq(0, 1, 0.2), nsmall=1),
                   las=1, cex.axis=0.7, tcl=-0.3)
    graphics::mtext('Cloglog', side=3, line=1.1, cex=0.85, font=2)
    graphics::mtext('Baja - alta', side=1, line=1.2, cex=0.75)
  }
  draw_figure <- function() {
    graphics::layout(matrix(1:4,nrow=1), widths=c(1,1,1,0.19))
    graphics::par(oma=c(2.1,0.8,2.1,0.5), bg='white', fg='#203447')
    for (i in seq_along(regs)) draw_panel(regs[i], i)
    draw_colorbar()
    graphics::mtext(expression(italic('Nelima doriae')),
                    side=3, outer=TRUE, line=0.6, cex=1.3, font=2)
    graphics::mtext('M200 proporcional | L / RM1 | WorldClim 2.1 (5 minutos)',
                    side=1, outer=TRUE, line=0.9, cex=0.8, col='#30475C')
  }
  pngfile <- file.path(output, 'FIGURA_Nelima_tres_regiones_azules_300dpi.png')
  tiffile <- file.path(output, 'FIGURA_Nelima_tres_regiones_azules_600dpi.tif')
  pdffile <- file.path(output, 'FIGURA_Nelima_tres_regiones_azules.pdf')
  grDevices::png(pngfile, width=5200, height=2300, res=300, bg='white')
  tryCatch(draw_figure(), finally=grDevices::dev.off())
  grDevices::tiff(tiffile, width=10400, height=4600, res=600,
                  compression='lzw', bg='white')
  tryCatch(draw_figure(), finally=grDevices::dev.off())
  grDevices::pdf(pdffile, width=17.3, height=7.65, onefile=FALSE,
                 useDingbats=FALSE, bg='white')
  tryCatch(draw_figure(), finally=grDevices::dev.off())

  # Mapas individuales, para reorganizar los paneles en la maquetacion editorial.
  for (i in seq_along(regs)) {
    region <- regs[i]
    path <- file.path(output, paste0('MAPA_', region, '_azules_600dpi.tif'))
    grDevices::tiff(path, width=4400, height=3600, res=600,
                    compression='lzw', bg='white')
    tryCatch({ draw_panel(region, i, show_title=FALSE) },
             finally=grDevices::dev.off())
  }

  diag <- do.call(rbind, diag)
  utils::write.csv(diag, file.path(output, '01_control_proyeccion.csv'),
                   row.names=FALSE, fileEncoding='UTF-8')
  input_files <- c(model_path, summary_path, occfile, bgfile, wc_files)
  utils::write.csv(data.frame(
      archivo=c('modelo_enmeval_local.rds','resumen_modelos_etapa19.csv',
                'presencias_484.csv','fondo_M200_proporcional.csv', wc_names),
      md5=md5(input_files)),
    file.path(output, '02_procedencia_MD5.csv'),
    row.names=FALSE, fileEncoding='UTF-8')
  writeLines(c(
    'NELIMA DORIAE | ETAPA 23 | MAPAS PUBLICABLES EN AZULES',
    'Fuente: GBIF.org (7 noviembre 2026): https://doi.org/10.15468/dl.vvfj7v',
    'Modelo candidato, NO definitivo: M200 proporcional al area; L/RM1.',
    'Se uso el modelo completo guardado por ENMeval en etapa 19: fc.L_rm.1.',
    'Proyeccion con terra::predict, manteniendo geometria original del raster.',
    'Control por region frente a predict.maxnet() en puntos de prueba reales.',
    paste('Version del script:', VERSION_ETAPA23),
    'WorldClim 2.1 5 minutos, BIO1/BIO4/BIO12/BIO15; clamping activado.',
    paste('Ruta local WorldClim:', normalizePath(wc_used, winslash='/')),
    'La salida cloglog es una puntuacion relativa de idoneidad climatica (0-1).',
    'No equivale a probabilidad de presencia, colonizacion o invasion.',
    'Las predicciones son proyectadas fuera del area M y requieren cautela.',
    'Los TIFF extrapolacion_estricta_* marcan valores fuera de los rangos',
    'univariados de presencia + fondo de calibracion (no son MOP ni MESS).',
    'La escala cromatica es fija (0-1) e identica en los tres paneles.',
    'La figura omite los puntos exactos de ocurrencia por precaucion.',
    'M200 y el uso de los 484 sitios siguen siendo decisiones exploratorias.',
    'Validacion espacial: omision media aproximada de 10.52%; sobre el umbral',
    'exploratorio de 10%; no etiquetar como mejor modelo definitivo.',
    paste('Etapa 16:', basename(d16)),
    paste('Etapa 19:', basename(d19)),
    'NO subir archivos PRIVADO_MODELOS_NO_COMPARTIR ni CSV con coordenadas.',
    'Se generaron GeoTIFF de prediccion y extrapolacion, TIFF 600 dpi, PNG, PDF.',
    'Los datos de la figura son predicciones del modelo real, NO sinteticos.'
  ), file.path(output, 'LEEME_resultados.txt'), useBytes=TRUE)
  writeLines(capture.output(sessionInfo()),
             file.path(output, 'sessionInfo.txt'))
  cat('\nETAPA 23 COMPLETADA.\n')
  print(diag, row.names=FALSE)
  cat('Figuras: ', output, '\n', sep='')
  cat('Archivo TIFF: ', tiffile, '\n', sep='')
  cat('Archivo PNG: ', pngfile, '\n', sep='')
  cat('Modelo y ocurrencias permanecen en sus carpetas privadas.\n')
})