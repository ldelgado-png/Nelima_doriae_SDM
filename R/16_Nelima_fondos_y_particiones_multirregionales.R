# Nelima doriae | ETAPA 16 | Fondos regionales reproducibles y particiones geograficas
# 07 noviembre 2026 | GBIF https://doi.org/10.15468/dl.vvfj7v
# REQUIERE: etapas 14 y 15 completadas, incluyendo 6 mascaras M exploratorias.
# Abrir Nelima_doriae_SDM.Rproj; ejecutar source(file.choose()).
# NO ajusta modelos; NO altera 01_preparar_datos.R, data/processed, resultados previos.
# Mantiene coordenadas de ocurrencias solo en el equipo local; no publicar sin revisar.
# Los fondos son una propuesta de sensibilidad; M200 y M500 NO se consideran definitivos.

local({
  root <- normalizePath(getwd(), winslash = '/', mustWork = TRUE)
  if (!file.exists(file.path(root, 'config.R')))
    stop('Abra Nelima_doriae_SDM.Rproj antes de ejecutar el script.')
  if (!requireNamespace('terra', quietly = TRUE)) stop('Instale terra primero.')
  if (!requireNamespace('geodata', quietly = TRUE)) stop('Instale geodata primero.')

  # Encontrar la etapa 15 mas reciente que contenga las seis mascaras.
  all_design <- list.dirs(file.path(root, 'results'), recursive = FALSE,
                          full.names = TRUE)
  all_design <- all_design[grepl('^regional_design_[0-9]{8}_[0-9]{6}$',
                                 basename(all_design))]
  if (!length(all_design)) stop('No encuentro resultados de etapa 15.')
  all_design <- all_design[order(file.info(all_design)$mtime, decreasing = TRUE)]
  stage15 <- NULL
  for (d in all_design) {
    f <- file.path(d, '06_alternativas_M_200_500km.csv')
    if (!file.exists(f)) next
    a <- read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
    required_cols <- c('region','distancia_buffer_km', 'celdas_M_clima_completo',
                       'area_terrestre_km2_aprox','archivo')
    if (!all(required_cols %in% names(a)) || nrow(a) != 6L) next
    paths <- file.path(d, 'M_EXPLORATORIOS', a$archivo)
    if (all(file.exists(paths))) { stage15 <- d; areas <- a; break }
  }
  if (is.null(stage15)) stop('No encuentro etapa 15 con las seis mascaras M.\n',
                              'Reejecute la etapa 15 con ',
                              'options(nelima.stage15_build_masks = TRUE).')
  regnames <- c('Europa', 'Argentina', 'Colombia')
  if (!setequal(areas$region, regnames) ||
      !setequal(as.integer(areas$distancia_buffer_km), c(200L, 500L)) ||
      anyDuplicated(paste(areas$region, areas$distancia_buffer_km)))
    stop('Tabla de las seis mascaras M no valida.')
  cat('Etapa 15:', stage15, '\n')

  # Tomar la misma etapa 14 indicada en el manifiesto de la etapa 15.
  manifest <- file.path(stage15, '05_fuentes_md5.csv')
  if (!file.exists(manifest)) stop('Falta 05_fuentes_md5.csv en etapa 15.')
  m <- read.csv(manifest, stringsAsFactors = FALSE, check.names = FALSE)
  if (!all(c('archivo', 'md5') %in% names(m))) stop('Manifiesto incompleto.')
  sel <- grep('03_one_per_cell_UNCERTAINTY_MAX10KM_OR_UNKNOWN.csv',
              m$archivo, fixed = TRUE)
  if (length(sel) != 1L) stop('No identifico fuente exacta de etapa 14.')
  stage14 <- dirname(m$archivo[sel])
  if (!file.exists(m$archivo[sel]) ||
      !identical(unname(tools::md5sum(m$archivo[sel])), as.character(m$md5[sel])))
    stop('La fuente de etapa 14 cambio desde etapa 15. No continuar.')
  prefile <- file.path(stage14, '05_one_per_cell_PRIMARY_CLIMATE_COMPLETE.csv')
  if (!file.exists(prefile)) stop('Falta escenario inicial de 505 celdas.')
  main <- read.csv(m$archivo[sel], stringsAsFactors = FALSE, check.names = FALSE)
  all505 <- read.csv(prefile, stringsAsFactors = FALSE, check.names = FALSE)
  main <- main[!is.na(main$climate_complete) & main$climate_complete, , drop = FALSE]
  preds <- c('bio1','bio4','bio12','bio15')
  req <- c('gbifID','continent','countryCode','longitude','latitude',
           'cell5_global_id','climate_complete',preds)
  if (!all(req %in% names(main)) || !all(req %in% names(all505)))
    stop('Faltan columnas de presencia en etapa 14.')
  if (nrow(main) != 484L || nrow(all505) != 505L ||
      anyDuplicated(main$cell5_global_id) || anyDuplicated(all505$cell5_global_id) ||
      !all(stats::complete.cases(main[, preds, drop = FALSE])))
    stop('Los conjuntos 484/505 no coinciden con el resultado anterior.')
  classify <- function(d) ifelse(d$continent == 'EUROPE', 'Europa',
                    ifelse(d$countryCode == 'AR', 'Argentina',
                    ifelse(d$countryCode == 'CO', 'Colombia', 'OTRO')))
  main$region <- classify(main)
  all505$region <- classify(all505)
  if (any(main$region == 'OTRO') || any(all505$region == 'OTRO'))
    stop('Existe una region inesperada.')
  nmain <- as.integer(table(factor(main$region, levels = regnames)))
  if (!identical(nmain, c(450L,23L,11L)))
    stop('Los recuentos del escenario de 484 celdas han cambiado.')
  # Grupos predefinidos para evaluacion entre regiones; NO independencia externa.
  main$fold_regional <- match(main$region, regnames)
  all505$fold_regional <- match(all505$region, regnames)
  
  wcdir <- file.path(root, 'data', 'raw', 'worldclim_2.1_5min_global')
  if (!dir.exists(wcdir)) stop('Falta cache WorldClim de la etapa 14.')
  wc <- geodata::worldclim_global(var = 'bio', res = 5, path = wcdir)
  if (terra::nlyr(wc) != 19L || any(abs(terra::res(wc)-1/12) > 1e-6))
    stop('No encuentro WorldClim 2.1 global a 5 minutos.')
  env <- wc[[c(1,4,12,15)]]
  names(env) <- preds
  global_grid <- terra::rast(nrows = 2160, ncols = 4320,
                              xmin = -180, xmax = 180, ymin = -90, ymax = 90,
                              crs = 'EPSG:4326')

  out <- file.path(root, 'results',
                   paste0('regional_backgrounds_', format(Sys.time(), '%Y%m%d_%H%M%S')))
  if (dir.exists(out)) stop('La carpeta de salida ya existe.')
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  write_csv <- function(data, name) {
    utils::write.csv(data, file.path(out, name),
                     row.names = FALSE, na = '', fileEncoding = 'UTF-8')
  }
  write_csv(main, '01_presencias_484_clima_completo_y_folds.csv')
  write_csv(all505, '02_presencias_505_sensibilidad_y_folds.csv')

  total_bg <- as.integer(getOption('nelima.stage16_background_n', 10000L))
  if (length(total_bg) != 1L || is.na(total_bg) ||
      total_bg < 3000L || total_bg > 30000L)
    stop('nelima.stage16_background_n debe estar entre 3000 y 30000.')
  # Para los fondos exploratorios se usa area terrestre y una alternativa
  # de igual numero por region; NO se presupone que ambos sean equivalentes.
  allocate <- function(weights, total) {
    z <- floor(total * weights / sum(weights))
    missing <- total - sum(z)
    if (missing) {
      remainder <- total * weights / sum(weights) - z
      pick <- order(remainder, decreasing = TRUE)[seq_len(missing)]
      z[pick] <- z[pick] + 1L
    }
    as.integer(z)
  }
  background_summary <- list()
  hashfiles <- character()
  set.seed(20261107)
  for (dist in c(200L,500L)) {
    idx <- match(regnames, areas$region[areas$distancia_buffer_km == dist])
    z <- areas[areas$distancia_buffer_km == dist, , drop = FALSE]
    z <- z[idx, , drop = FALSE]
    if (anyNA(idx)) stop('Falta una region en M', dist)
    stopifnot(identical(z$region, regnames))
    goals <- list(proporcional_area = allocate(z$area_terrestre_km2_aprox, total_bg),
                  igual_por_region = allocate(rep(1, length(regnames)), total_bg))
    for (j in seq_along(goals)) {
      if (any(goals[[j]] < 500))
        stop('El numero minimo de fondos por region es insuficiente.')
    }
    pool <- list()
    for (i in seq_along(regnames)) {
      reg <- regnames[i]
      maskfile <- file.path(stage15, 'M_EXPLORATORIOS', z$archivo[i])
      mask <- terra::rast(maskfile)
      if (terra::nlyr(mask) != 1L ||
          any(abs(terra::res(mask) - 1/12) > 1e-6))
        stop('Mascara M incompatible: ', maskfile)
      nvalid <- as.integer(terra::global(mask, 'sum', na.rm = TRUE)[1, 1])
      if (!is.finite(nvalid) || nvalid != as.integer(z$celdas_M_clima_completo[i]))
        stop('El numero de celdas de M difiere del archivo de etapa 15: ', maskfile)
      main_reg <- main[main$region == reg, , drop = FALSE]
      xy <- as.matrix(main_reg[,c('longitude','latitude'),drop=FALSE])
      extracted <- terra::extract(mask, xy)
      if (anyNA(extracted[[1]]))
        stop('Una presencia del escenario 484 esta fuera de M ', dist, ' ', reg)
      need <- max(vapply(goals, function(x) x[i], integer(1)))
      if (need + nrow(all505[all505$region == reg, , drop = FALSE]) >= nvalid)
        stop('Pocos pixeles libres para el fondo en ', reg, ' M', dist,
             '. Reduzca nelima.stage16_background_n.')
      # Sobremuestreo para eliminar celdas de presencia sin devolver menos de n.
      to_sample <- min(nvalid, need + nrow(all505[all505$region == reg, ]) + 300L)
      # Semilla independiente por M y region; los fondos se guardan para replicar.
      set.seed(20261107 + 7L * dist + 19L * i)
      sampled <- terra::spatSample(mask, size = to_sample, method = 'random',
                                  replace = FALSE, na.rm = TRUE, as.points = TRUE,
                                  exhaustive = TRUE, warn = FALSE)
      sxy <- terra::crds(sampled, df = TRUE)
      if (!all(c('x','y') %in% names(sxy)))
        stop('La version de terra devolvio coordenadas inesperadas.')
      scl <- terra::cellFromXY(global_grid, as.matrix(sxy[,c('x','y')]))
      exclude <- all505$cell5_global_id[all505$region == reg]
      keep <- !is.na(scl) & !duplicated(scl) & !(scl %in% exclude)
      sxy <- sxy[keep, , drop = FALSE]
      scl <- scl[keep]
      if (nrow(sxy) < need)
        stop('Fondo disponible insuficiente: ', reg, ', M', dist, '. Revisar.');
      # Se fija un conjunto maestro para que los dos esquemas compartan el pool.
      pool[[reg]] <- data.frame(longitude = sxy$x, latitude = sxy$y,
                                region = reg, cell5_global_id = scl,
                                stringsAsFactors = FALSE)
      cat('M', dist, ' / ', reg, ': ', nvalid,
          ' celdas validas; pool de ', nrow(pool[[reg]]), '\n', sep='')
    }
    for (design in names(goals)) {
      pieces <- lapply(seq_along(regnames), function(i) {
        n <- goals[[design]][i]
        pool[[regnames[i]]][seq_len(n), , drop = FALSE]
      })
      bg <- do.call(rbind, pieces)
      rownames(bg) <- NULL
      bg$fold_regional <- match(bg$region, regnames)
      if (nrow(bg) != total_bg || anyDuplicated(bg$cell5_global_id) ||
          any(bg$cell5_global_id %in% all505$cell5_global_id))
        stop('Error en cantidad, duplicados o superposicion de fondo y presencia.')
      # Los archivos contienen XY + los cuatro predictores usados por ENMeval.
      ex <- terra::extract(env, as.matrix(bg[,c('longitude','latitude')]))
      if (nrow(ex) != nrow(bg) || any(!stats::complete.cases(ex[,preds,drop=FALSE])))
        stop('Fondo con clima incompleto. Revisar mascara de etapa 15.')
      bg <- cbind(bg, ex[,preds,drop=FALSE])
      fname <- paste0('03_fondo_M', dist, '_', design, '.csv')
      write_csv(bg, fname)
      hashfiles <- c(hashfiles, file.path(out, fname))
      ns <- as.integer(table(factor(bg$region, levels=regnames)))
      background_summary[[length(background_summary)+1L]] <- data.frame(
        dominio = paste0('M',dist), criterio_fondo = design,
        region = regnames, presencias_484 = nmain,
        area_M_km2 = z$area_terrestre_km2_aprox,
        celdas_M = z$celdas_M_clima_completo,
        fondos = ns,
        fold = seq_along(regnames))
      cat(fname, ' => ', paste(ns, collapse = '/'), '\n', sep = '')
    }
  }
  write_csv(do.call(rbind, background_summary), '04_resumen_diseno_fondos.csv')
  write_csv(data.frame(archivo = c(m$archivo[sel], prefile,
                                   file.path(stage15, '06_alternativas_M_200_500km.csv'),
                                   file.path(stage15,'M_EXPLORATORIOS',areas$archivo)),
                       md5 = unname(tools::md5sum(c(m$archivo[sel], prefile,
                                   file.path(stage15, '06_alternativas_M_200_500km.csv'),
                                   file.path(stage15,'M_EXPLORATORIOS',areas$archivo))))),
            '05_fuentes_md5.csv')
  write_csv(data.frame(archivo=basename(hashfiles),
                       md5=unname(tools::md5sum(hashfiles))),
            '06_fondos_md5.csv')
  writeLines(c(
    'NELIMA DORIAE: ETAPA 16 - fondos experimentales, NO modelos ajustados.',
    'Fuente de datos: https://doi.org/10.15468/dl.vvfj7v',
    paste('Etapa 14 verificada:', stage14),
    paste('Etapa 15:', stage15),
    paste('WorldClim: 2.1 global, 5 minutos; predictores: ',paste(preds,collapse=', ')),
    'Presencias primarias: 484 celdas (Europa 450; Argentina 23; Colombia 11).',
    'Analisis de sensibilidad: 505 celdas (Europa 469; Argentina 25; Colombia 11).',
    'IMPORTANTE: las mascaras M de etapa 15 proceden de las 505 celdas iniciales,',
    'incluso en el escenario principal con 484 celdas. Esto debe declararse y auditarse.',
    'M200 y M500: hipotesis de accesibilidad exploratorias por buffer (sin cierre biogeografico).',
    'Fondos: 10000 puntos por dominio y diseno, estratificados por region.',
    'Proporcional_area asigna el numero de puntos segun el area terrestre de M de cada region.',
    'Igual_por_region asigna aproximadamente un tercio del fondo a cada region.',
    'Se excluyeron las 505 celdas de presencia inicial del fondo, en ambos disenos.',
    'Dentro de cada region se muestrearon celdas climaticamente validas al azar, sin reemplazo.',
    'Los dos esquemas de fondo comparten el mismo pool regional aleatorio de cada dominio.',
    'Grupos regionales para evaluacion: 1 Europa; 2 Argentina; 3 Colombia.',
    'Esta evaluacion es por omision regional, no una validacion verdaderamente externa.',
    'Analizar ademas particiones espaciales intrarregionales y cambios en M.',
    'Todos los CSV de presencias contienen coordenadas y son de uso LOCAL.',
    'No se han ajustado modelos, ni cambiado decisiones ni datos historicos.',
    paste('Sesion:', R.version.string)), file.path(out, 'LEEME_metodologia.txt'))
  writeLines(capture.output(sessionInfo()), file.path(out, 'sessionInfo.txt'))
  cat('\nETAPA 16 COMPLETADA\n')
  print(do.call(rbind, background_summary), row.names = FALSE)
  cat('\nCarpeta:', normalizePath(out, winslash = '/'), '\n')
  cat('Para compartir: 04_resumen_diseno_fondos.csv y LEEME_metodologia.txt.\n')
  cat('No se ajustaron modelos.\n')
})