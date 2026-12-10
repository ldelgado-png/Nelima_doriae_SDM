# Nelima doriae | Etapa 18 | Auditoria de particiones espaciales INTRARREGIONALES
# Fuente: GBIF.org (7 noviembre 2026): https://doi.org/10.15468/dl.vvfj7v
# Requiere etapa 16 COMPLETADA. Solo prepara particiones; NO ajusta modelos.
# Abre Nelima_doriae_SDM.Rproj en RStudio y ejecuta: source(file.choose())
# Los archivos locales con IDs de celdas y coordenadas no se deben publicar.

local({
  root <- normalizePath(getwd(), winslash = '/', mustWork = TRUE)
  if (!file.exists(file.path(root, 'config.R')))
    stop('Abra el proyecto Nelima_doriae_SDM.Rproj primero.')
  regions <- c('Europa', 'Argentina', 'Colombia')
  designs <- c('M200_proporcional_area', 'M200_igual_por_region',
               'M500_proporcional_area', 'M500_igual_por_region')
  axes <- c('latitude', 'longitude')
  # El ejercicio de bandas es un diagnostico; no reemplaza el leave-one-region-out.
  supplied <- getOption('nelima.stage18_stage16_dir', NULL)
  if (is.null(supplied)) {
    candidates <- list.dirs(file.path(root, 'results'), recursive = FALSE, full.names = TRUE)
    candidates <- candidates[grepl('^regional_backgrounds_[0-9]{8}_[0-9]{6}$', basename(candidates))]
    if (!length(candidates)) stop('No se encontro carpeta de etapa 16.')
    candidates <- candidates[order(file.info(candidates)$mtime, decreasing = TRUE)]
  } else {
    candidates <- normalizePath(supplied, winslash = '/', mustWork = TRUE)
  }
  wanted <- c('01_presencias_484_clima_completo_y_folds.csv',
              paste0('03_fondo_', designs, '.csv'), '06_fondos_md5.csv')
  available <- vapply(candidates, function(d) all(file.exists(file.path(d, wanted))), logical(1))
  if (!any(available)) stop('No hay etapa 16 completa con todos sus fondos.')
  source_dir <- candidates[which(available)[1L]]
  read_csv <- function(file) utils::read.csv(file, check.names = FALSE,
                                    stringsAsFactors = FALSE, fileEncoding = 'UTF-8')
  manifest <- read_csv(file.path(source_dir, '06_fondos_md5.csv'))
  if (!all(c('archivo', 'md5') %in% names(manifest)) || anyDuplicated(manifest$archivo))
    stop('Manifiesto MD5 de etapa 16 invalido.')
  for (file in paste0('03_fondo_', designs, '.csv')) {
    j <- which(manifest$archivo == file)
    if (length(j) != 1L ||
        !identical(unname(tools::md5sum(file.path(source_dir, file))), as.character(manifest$md5[j])))
      stop('Fondo no coincide con el manifiesto MD5: ', file)
  }
  occ_file <- file.path(source_dir, '01_presencias_484_clima_completo_y_folds.csv')
  occ <- read_csv(occ_file)
  needed <- c('longitude','latitude','region','cell5_global_id',
              'bio1','bio4','bio12','bio15')
  validate <- function(x, file, n) {
    if (!all(needed %in% names(x)) || nrow(x) != n ||
        anyNA(x$cell5_global_id) || anyDuplicated(x$cell5_global_id) ||
        anyNA(x$region) || !all(x$region %in% regions) ||
        !all(stats::complete.cases(x[, c('longitude','latitude',
                                         'bio1','bio4','bio12','bio15'), drop=FALSE])))
      stop('Entrada no valida: ', file)
  }
  validate(occ, 'presencias', 484L)
  if (!identical(as.integer(table(factor(occ$region, levels=regions))),
                 c(450L,23L,11L))) stop('Recuento regional inesperado.')

  # Cortes de banda exclusivamente a partir de las presencias de cada region.
  # Se eligen entre coordenadas distintas para no partir un mismo valor.
  # Cada banda contiene aprox. un tercio de las presencias regionales.
  # Los puntos de fondo heredan esos mismos cortes; no se usan para elegirlos.
  choose_cuts <- function(z, min_per_fold = 2L) {
    zz <- sort(unique(as.numeric(z)))
    if (length(zz) < 3L) stop('Menos de 3 coordenadas distintas en una region.')
    middle <- zz[-length(zz)] + diff(zz) / 2
    cum <- vapply(middle, function(x) sum(z <= x), integer(1))
    n <- length(z)
    target1 <- n / 3; target2 <- 2 * n / 3
    # Buscar pares de umbrales sin dividir coordenadas identicas.
    ok1 <- which(cum >= min_per_fold & cum <= n - 2L * min_per_fold)
    ok2 <- which(cum >= 2L * min_per_fold & cum <= n - min_per_fold)
    if (!length(ok1) || !length(ok2)) stop('No hay cortes con tres grupos suficientes.')
    candidates <- expand.grid(i = ok1, j = ok2)
    candidates <- candidates[candidates$i < candidates$j, , drop=FALSE]
    if (!nrow(candidates)) stop('No hay parejas de cortes validas.')
    n1 <- cum[candidates$i]
    n2 <- cum[candidates$j] - cum[candidates$i]
    n3 <- n - cum[candidates$j]
    candidates <- candidates[n1 >= min_per_fold & n2 >= min_per_fold &
                             n3 >= min_per_fold, , drop=FALSE]
    if (!nrow(candidates)) stop('No se consiguen 3 bandas suficientemente pobladas.')
    score <- abs(cum[candidates$i] - target1) + abs(cum[candidates$j] - target2)
    best <- candidates[which.min(score), , drop=FALSE]
    c(middle[best$i], middle[best$j])
  }
  assign_band <- function(v, cuts) 1L + as.integer(v > cuts[1L]) + as.integer(v > cuts[2L])
  out <- file.path(root, 'results',
                   paste0('regional_spatial_folds_', format(Sys.time(), '%Y%m%d_%H%M%S')))
  dir.create(out, recursive = TRUE)
  priv <- file.path(out, 'PRIVADO_IDS_CELDAS_NO_COMPARTIR')
  dir.create(priv)
  write_csv <- function(x, path) utils::write.csv(x, path, row.names=FALSE,
                                        na='', fileEncoding='UTF-8')
  report <- list(); diagnostics <- list(); source_paths <- occ_file
  for (axis in axes) {
    cuts <- lapply(regions, function(region) {
      choose_cuts(occ[occ$region == region, axis], min_per_fold = 2L)
    })
    names(cuts) <- regions
    occ_grp <- integer(nrow(occ))
    for (r in regions) {
      ind <- which(occ$region == r)
      occ_grp[ind] <- assign_band(occ[[axis]][ind], cuts[[r]])
    }
    if (!all(occ_grp %in% 1:3) || any(table(occ_grp) < 10L))
      stop('Faltan grupos de presencias validos en el eje ', axis)
    local_occ <- data.frame(cell5_global_id=occ$cell5_global_id, fold=occ_grp,
                            region=occ$region, stringsAsFactors=FALSE)
    write_csv(local_occ, file.path(priv, paste0('presencias_folds_',axis,'.csv')))
    for (design in designs) {
      fname <- paste0('03_fondo_', design, '.csv')
      bg <- read_csv(file.path(source_dir, fname))
      validate(bg, fname, 10000L)
      if (any(bg$cell5_global_id %in% occ$cell5_global_id))
        stop('Fondos superpuestos con presencias: ', fname)
      bg_grp <- integer(nrow(bg))
      for (r in regions) {
        ind <- which(bg$region == r)
        bg_grp[ind] <- assign_band(bg[[axis]][ind], cuts[[r]])
      }
      if (any(!bg_grp %in% 1:3)) stop('Fondo con banda no valida.')
      local_bg <- data.frame(cell5_global_id=bg$cell5_global_id, fold=bg_grp,
                             region=bg$region, stringsAsFactors=FALSE)
      write_csv(local_bg, file.path(priv, paste0('fondo_',design,'_folds_',axis,'.csv')))
      source_paths <- c(source_paths, file.path(source_dir, fname))
      for (r in regions) for (k in 1:3) {
        o <- sum(occ$region == r & occ_grp == k)
        b <- sum(bg$region == r & bg_grp == k)
        report[[length(report)+1L]] <- data.frame(
          dominio=sub('_.*$','',design),
          fondo=sub('^M[0-9]+_','',design),
          orientacion=if (axis == 'latitude') 'bandas_latitud' else 'bandas_longitud',
          region=r, fold=k, presencias_validacion=o, fondo_validacion=b,
          presencias_entrenamiento_region=sum(occ$region == r)-o,
          presencias_entrenamiento_total=484L-sum(occ_grp == k),
          advertencia_bajo_n=(o < 3L),
          advertencia_fondo_reducido=(b < 30L), stringsAsFactors=FALSE)
      }
      diagnostics[[length(diagnostics)+1L]] <- data.frame(
        dominio=sub('_.*$','',design),
        fondo=sub('^M[0-9]+_','',design),
        orientacion=if (axis == 'latitude') 'bandas_latitud' else 'bandas_longitud',
        total_presencias=length(occ_grp), total_fondo=length(bg_grp),
        min_presencias_en_fold=min(tabulate(occ_grp, nbins=3)),
        min_fondo_en_fold=min(tabulate(bg_grp, nbins=3)),
        min_presencias_region_fold=min(vapply(regions, function(r)
          min(tabulate(occ_grp[occ$region==r], nbins=3)), integer(1))),
        min_fondo_region_fold=min(vapply(regions, function(r)
          min(tabulate(bg_grp[bg$region==r], nbins=3)), integer(1))),
        stringsAsFactors=FALSE)
    }
  }
  tab <- do.call(rbind, report)
  dia <- do.call(rbind, diagnostics)
  write_csv(tab, file.path(out, '01_conteos_particiones_intrarregionales.csv'))
  write_csv(dia, file.path(out, '02_comprobaciones_particiones.csv'))
  source_paths <- unique(source_paths)
  write_csv(data.frame(archivo=basename(source_paths),
                       md5=unname(tools::md5sum(source_paths))),
            file.path(out, '03_integridad_entradas_md5.csv'))
  writeLines(c(
    'ETAPA 18 | Nelima doriae | Bandas espaciales intrarregionales exploratorias.',
    'GBIF DOI: https://doi.org/10.15468/dl.vvfj7v',
    'NO se ajustaron modelos. Las bandas NO constituyen validacion definitiva.',
    'Se crean 3 grupos regionales por latitud y otros 3 por longitud.',
    'En cada orientacion, el fold 1/2/3 agrupa una banda de CADA region.',
    'Al validar un fold, los otros dos incluyen presencias de todas las regiones.',
    'Los fondos se asignan con los umbrales de las presencias (no se ajustan con el fondo).',
    'No hay distancia tampon entre bandas: la independencia espacial no esta garantizada.',
    'En Argentina (23 presencias) y Colombia (11 presencias) los tamaños por fold',
    'son pequeños; ningun AUC/CBI regional debe sobreinterpretarse.',
    'Revisar 02_comprobaciones_particiones.csv para fondos reducidos por banda.',
    'No publicar PRIVADO_IDS_CELDAS_NO_COMPARTIR; las IDs permiten geolocalizar celdas.',
    'Compartir solamente el comprimido diagnostico seguro.',
    'No se modifican archivos originales ni resultados anteriores.'
  ), file.path(out, 'LEEME.txt'))
  writeLines(capture.output(sessionInfo()), file.path(out, 'sessionInfo.txt'))
  safe <- c('01_conteos_particiones_intrarregionales.csv',
            '02_comprobaciones_particiones.csv',
            '03_integridad_entradas_md5.csv', 'LEEME.txt','sessionInfo.txt')
  wd <- getwd()
  tryCatch({
    setwd(out)
    utils::tar('diagnosticos_particiones_etapa18.tar.gz', files=safe,
               compression='gzip', tar='internal')
  }, finally=setwd(wd))
  cat('\nETAPA 18 TERMINADA: resumen de las particiones por region y eje.\n')
  print(dia, row.names=FALSE)
  cat('\nRevisar advertencias por banda: ',
      sum(tab$advertencia_bajo_n | tab$advertencia_fondo_reducido), '\n', sep='')
  cat('Archivo para compartir: ', file.path(out,'diagnosticos_particiones_etapa18.tar.gz'), '\n', sep='')
  cat('No se ajustaron modelos. Conservar en privado IDs de celdas y fondos.\n')
})