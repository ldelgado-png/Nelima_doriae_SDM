# Nelima doriae | ETAPA 17 | Ajuste conjunto Europa-Argentina-Colombia
# Fuente: GBIF (7 noviembre 2026) https://doi.org/10.15468/dl.vvfj7v
# Entradas: resultados COMPLETADOS de la etapa 16; NO reutiliza pilotos europeos.
# Requiere ENMeval >= 2.0.5, maxnet, terra/geodata usados en las etapas previas.
# Se ejecuta en RStudio abriendo Nelima_doriae_SDM.Rproj:
#   source(file.choose())
# IMPORTANTE: los objetos .rds contienen datos de ocurrencia y son SOLO LOCALES.
# NO publica archivos, ni modifica modelos anteriores, ni decide modelo definitivo.

local({
  root <- normalizePath(getwd(), winslash = '/', mustWork = TRUE)
  if (!file.exists(file.path(root, 'config.R'))) {
    stop('Abra primero Nelima_doriae_SDM.Rproj en RStudio.')
  }
  for (pkg in c('ENMeval', 'maxnet')) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop('Falta el paquete ', pkg, '. Instale con install.packages("', pkg, '")')
    }
  }
  v <- utils::packageVersion('ENMeval')
  if (v < '2.0.5' || v >= '3.0.0') {
    stop('El script requiere la interfaz ENMeval 2.0.5-2.x; instalado: ', v)
  }
  regions <- c('Europa', 'Argentina', 'Colombia')
  preds <- c('bio1', 'bio4', 'bio12', 'bio15')
  fc <- as.character(getOption('nelima.stage17_fc', c('L', 'LQ')))
  rm <- as.numeric(getOption('nelima.stage17_rm', c(1, 2, 4)))
  if (!length(fc) || anyDuplicated(fc) ||
      any(!fc %in% c('L', 'LQ', 'LQH', 'H')) ||
      !length(rm) || anyDuplicated(rm) || any(!is.finite(rm) | rm <= 0)) {
    stop('La cuadrícula debe tener clases L/LQ/LQH/H y RM positivos, sin duplicados.')
  }
  keep_models <- isTRUE(getOption('nelima.stage17_save_models', TRUE))
  designs_all <- c('M200_proporcional_area', 'M200_igual_por_region',
                   'M500_proporcional_area', 'M500_igual_por_region')
  designs <- as.character(getOption('nelima.stage17_designs', designs_all))
  if (!length(designs) || anyDuplicated(designs) ||
      !all(designs %in% designs_all)) {
    stop('nelima.stage17_designs debe contener subconjunto de ',
         paste(designs_all, collapse = ', '))
  }

  # Elegir la última salida de etapa 16 con archivos COMPLETOS.
  supplied <- getOption('nelima.stage17_stage16_dir', NULL)
  if (!is.null(supplied)) {
    candidates <- normalizePath(supplied, winslash = '/', mustWork = TRUE)
  } else {
    candidates <- list.dirs(file.path(root, 'results'), recursive = FALSE,
                             full.names = TRUE)
    candidates <- candidates[grepl('^regional_backgrounds_[0-9]{8}_[0-9]{6}$',
                                    basename(candidates))]
    if (length(candidates)) {
      candidates <- candidates[order(file.info(candidates)$mtime,
                                      decreasing = TRUE)]
    }
  }
  required <- c('01_presencias_484_clima_completo_y_folds.csv',
                '02_presencias_505_sensibilidad_y_folds.csv',
                paste0('03_fondo_', designs_all, '.csv'),
                '04_resumen_diseno_fondos.csv', '06_fondos_md5.csv')
  source_dir <- NULL
  for (d in candidates) {
    if (all(file.exists(file.path(d, required)))) {
      source_dir <- d
      break
    }
  }
  if (is.null(source_dir)) {
    stop('No encuentro resultados COMPLETOS de etapa 16. ',
         'Ejecute antes 16_Nelima_fondos_y_particiones_multirregionales.R ',
         'y compruebe que se imprimió ETAPA 16 COMPLETADA.')
  }
  cat('\nETAPA 16 VERIFICABLE: ', source_dir, '\n', sep = '')
  read_input <- function(name) {
    utils::read.csv(file.path(source_dir, name),
                    stringsAsFactors = FALSE, check.names = FALSE,
                    fileEncoding = 'UTF-8')
  }
  chk <- read_input('06_fondos_md5.csv')
  if (!all(c('archivo', 'md5') %in% names(chk)) ||
      anyDuplicated(chk$archivo) || anyNA(chk$archivo) || anyNA(chk$md5)) {
    stop('Manifiesto 06_fondos_md5.csv inválido.')
  }
  for (name in paste0('03_fondo_', designs, '.csv')) {
    i <- which(chk$archivo == name)
    if (length(i) != 1L ||
        !identical(unname(tools::md5sum(file.path(source_dir, name))),
                   as.character(chk$md5[i]))) {
      stop('El fondo ha cambiado desde la etapa 16: ', name)
    }
  }
  primary <- read_input('01_presencias_484_clima_completo_y_folds.csv')
  all505 <- read_input('02_presencias_505_sensibilidad_y_folds.csv')
  needed <- c('longitude', 'latitude', 'cell5_global_id',
              'region', 'fold_regional', preds)
  check_coordinates <- function(x, name, n_expected) {
    missing <- setdiff(needed, names(x))
    if (length(missing)) stop(name, ' no contiene columnas: ',
                              paste(missing, collapse = ', '))
    if (nrow(x) != n_expected || anyDuplicated(x$cell5_global_id) ||
        anyNA(x$cell5_global_id)) stop(name, ': n o IDs de celda inválidos.')
    if (anyNA(x$region) || !all(x$region %in% regions) ||
        !all(as.integer(x$fold_regional) == match(x$region, regions))) {
      stop(name, ': regiones o particiones inconsistentes.')
    }
    xy <- as.matrix(x[, c('longitude', 'latitude'), drop = FALSE])
    z <- as.matrix(x[, preds, drop = FALSE])
    if (!all(is.finite(xy)) || any(abs(xy[,1]) > 180) ||
        any(abs(xy[,2]) > 90) || !all(is.finite(z))) {
      stop(name, ': valores climáticos o coordenadas inválidos.')
    }
    invisible(TRUE)
  }
  check_coordinates(primary, 'Presencias primarias', 484L)
  check_coordinates(all505, 'Presencias de sensibilidad', 505L)
  main_counts <- as.integer(table(factor(primary$region, levels = regions)))
  if (!identical(main_counts, c(450L, 23L, 11L))) {
    stop('Se esperaban 450/23/11 presencias primarias por región.')
  }
  if (!all(primary$cell5_global_id %in% all505$cell5_global_id)) {
    stop('Al menos una celda principal no está en el escenario de 505.')
  }
  if (!all(as.integer(primary$fold_regional) %in% 1:3)) {
    stop('Los grupos regionales deben tener códigos 1,2,3.')
  }
  bg_cache <- list()
  for (design in designs) {
    name <- paste0('03_fondo_', design, '.csv')
    bg <- read_input(name)
    check_coordinates(bg, name, 10000L)
    if (any(bg$cell5_global_id %in% all505$cell5_global_id)) {
      stop('Presencias de etapa 14 superpuestas al fondo: ', name)
    }
    counts <- as.integer(table(factor(bg$region, levels = regions)))
    if (any(counts < 500L)) stop('Fondo regional insuficiente: ', name)
    bg_cache[[design]] <- bg
  }
  cat('\nPRESENCIAS: ', paste(main_counts, collapse = '/'),
      ' (Europa/Argentina/Colombia); total ', nrow(primary), '\n', sep = '')
  cat('Configuraciones por diseño: ', length(fc) * length(rm), '\n', sep = '')
  cat('Diseños: ', paste(designs, collapse = ', '), '\n', sep = '')

  stamp <- format(Sys.time(), '%Y%m%d_%H%M%S')
  out <- file.path(root, 'results', paste0('joint_enmeval_', stamp))
  if (dir.exists(out)) stop('La carpeta de salida ya existe: ', out)
  dir.create(out, recursive = TRUE)
  if (keep_models) dir.create(file.path(out, 'PRIVADO_MODELOS_NO_COMPARTIR'))
  write_csv <- function(x, fname) {
    utils::write.csv(x, file.path(out, fname),
                     row.names = FALSE, na = '', fileEncoding = 'UTF-8')
  }
  log_file <- file.path(out, 'log_ejecucion.txt')
  logit <- function(...) {
    msg <- paste0(...)
    cat(msg, '\n')
    cat(msg, '\n', file = log_file, append = TRUE)
  }
  logit('ETAPA 17 | Nelima doriae | ', format(Sys.time(), usetz = TRUE))
  logit('GBIF: https://doi.org/10.15468/dl.vvfj7v')
  logit('Paquetes ENMeval ', as.character(v),
        ' / maxnet ', as.character(utils::packageVersion('maxnet')))
  logit('SWD con 484 celdas, BIO1/BIO4/BIO12/BIO15; sin rasters proyectados')
  logit('Validación: leave-one-region-out; fondo validación=partición; doClamp=TRUE')
  logit('Advertencia: M200 y M500 exploratorios; no se selecciona modelo definitivo')

  occ_swd <- primary[, c('longitude', 'latitude', preds), drop = FALSE]
  tables_summary <- list()
  tables_folds <- list()
  control <- list()
  errors <- list()
  warn_logs <- list()
  for (design in designs) {
    bg <- bg_cache[[design]]
    bg_swd <- bg[, c('longitude', 'latitude', preds), drop = FALSE]
    current_bg_counts <- as.integer(table(factor(bg$region, levels = regions)))
    control[[design]] <- data.frame(
      dominio = sub('_.*$', '', design),
      fondo = sub('^M[0-9]+_', '', design),
      region = regions, fold = 1:3,
      n_presencias = main_counts, n_fondo = current_bg_counts,
      n_entrenamiento_si_se_excluye_region = nrow(primary) - main_counts,
      stringsAsFactors = FALSE)
    logit('\nINICIANDO ', design, ' | fondo ',
          paste(current_bg_counts, collapse = '/'))
    warnings_this <- character()
    started <- Sys.time()
    ev <- tryCatch(
      withCallingHandlers({
        ENMeval::ENMevaluate(
          occs = occ_swd,
          bg = bg_swd,
          tune.args = list(fc = fc, rm = rm),
          partitions = 'user',
          user.grp = list(occs.grp = as.integer(primary$fold_regional),
                          bg.grp = as.integer(bg$fold_regional)),
          algorithm = 'maxnet',
          other.settings = list(validation.bg = 'partition',
                                pred.type = 'cloglog',
                                abs.auc.diff = FALSE,
                                addsamplestobackground = TRUE),
          doClamp = TRUE,
          raster.preds = FALSE,
          overlap = FALSE,
          parallel = FALSE,
          quiet = FALSE,
          taxon.name = 'Nelima doriae')
      }, warning = function(w) {
        warnings_this <<- c(warnings_this, conditionMessage(w))
        invokeRestart('muffleWarning')
      }),
      error = function(e) {
        errors[[design]] <<- data.frame(diseño = design,
                  error = conditionMessage(e), stringsAsFactors = FALSE)
        NULL
      })
    elapsed <- round(as.numeric(difftime(Sys.time(), started, units='mins')), 2)
    if (length(warnings_this)) {
      warn_logs[[design]] <- data.frame(diseño = design,
                               aviso = unique(warnings_this),
                               stringsAsFactors = FALSE)
    }
    if (is.null(ev)) {
      logit('FALLÓ ', design, '. Revise 08_errores.csv; otros diseños continúan.')
      next
    }
    res <- as.data.frame(ENMeval::eval.results(ev))
    part <- as.data.frame(ENMeval::eval.results.partitions(ev))
    if (!all(c('tune.args', 'fc', 'rm', 'or.10p.avg',
               'auc.val.avg', 'AICc', 'ncoef') %in% names(res)) ||
        !all(c('tune.args', 'fold', 'auc.val', 'or.10p') %in% names(part))) {
      errors[[design]] <- data.frame(diseño = design,
                   error = paste0('Columnas de ENMeval inesperadas: resumen=',
                                  paste(names(res), collapse=','),
                                  ' / folds=', paste(names(part), collapse=',')),
                   stringsAsFactors = FALSE)
      logit('SALIDA NO RECONOCIDA en ', design, ', inspectar versión de ENMeval.')
      next
    }
    if (nrow(res) != length(fc) * length(rm)) {
      errors[[design]] <- data.frame(diseño = design,
                          error = 'Número de configuraciones inesperado.',
                          stringsAsFactors = FALSE)
      logit('CONFIGURACIONES INCOMPLETAS en ', design)
      next
    }
    part$fold <- suppressWarnings(as.integer(as.character(part$fold)))
    if (anyNA(part$fold) || any(!part$fold %in% 1:3)) {
      errors[[design]] <- data.frame(diseño = design,
                          error = 'Etiquetas de folds no reconocidas.',
                          stringsAsFactors = FALSE)
      logit('FOLDS NO RECONOCIDOS en ', design)
      next
    }
    if (anyDuplicated(paste(part$tune.args, part$fold)) ||
        nrow(part) != 3L * nrow(res)) {
      errors[[design]] <- data.frame(diseño = design,
                          error = 'No hay exactamente 3 folds por candidato.',
                          stringsAsFactors = FALSE)
      logit('RESULTADO POR FOLD INCOMPLETO en ', design)
      next
    }
    domain <- sub('_.*$', '', design)
    bgtype <- sub('^M[0-9]+_', '', design)
    res$dominio <- domain
    res$criterio_fondo <- bgtype
    res$folds_con_auc_y_omision <- vapply(res$tune.args, function(id) {
      subset <- part[part$tune.args == id, , drop = FALSE]
      sum(is.finite(subset$auc.val) & is.finite(subset$or.10p))
    }, integer(1))
    res$eval_3_regiones_completa <- res$folds_con_auc_y_omision == 3L
    # El umbral histórico se CONSERVA para diagnóstico, no elige modelos.
    res$omision_menor_igual_0_10 <- is.finite(res$or.10p.avg) &
      res$or.10p.avg <= 0.10
    res$advertencia_AICc <- 'Solo comparar dentro del mismo dominio y fondo'
    part$dominio <- domain
    part$criterio_fondo <- bgtype
    part$region_validacion <- regions[part$fold]
    part$n_presencias_validacion <- main_counts[part$fold]
    part$n_fondos_validacion <- current_bg_counts[part$fold]
    tables_summary[[design]] <- res
    tables_folds[[design]] <- part
    write_csv(res, paste0('por_diseno_', design, '_resumen.csv'))
    write_csv(part, paste0('por_diseno_', design, '_folds.csv'))
    if (keep_models) {
      saveRDS(ev, file.path(out, 'PRIVADO_MODELOS_NO_COMPARTIR',
                            paste0('ENMevaluation_', design, '.rds')))
    }
    logit('COMPLETADO ', design, ' | ', nrow(res),
          ' configuraciones | ', nrow(part),
          ' filas de validación | ', elapsed, ' min')
    logit('Omisiones <= 10%: ', sum(res$omision_menor_igual_0_10),
          ' (diagnóstico, no selección)')
  }
  write_csv(do.call(rbind, control), '03_tamanos_regionales_entrenamiento_validacion.csv')
  if (length(tables_summary)) {
    all_summary <- do.call(rbind, tables_summary)
    all_folds <- do.call(rbind, tables_folds)
    rownames(all_summary) <- NULL
    rownames(all_folds) <- NULL
    write_csv(all_summary, '01_resultados_todos_los_modelos.csv')
    write_csv(all_folds, '02_resultados_por_region.csv')
    # Ordenación solo descriptiva; NO prioriza AICc entre dominios.
    order_rows <- order(all_summary$dominio, all_summary$criterio_fondo,
                        !all_summary$eval_3_regiones_completa,
                        all_summary$or.10p.avg, na.last = TRUE)
    write_csv(all_summary[order_rows, , drop = FALSE],
              '04_modelos_ordenados_para_revision_NO_SELECCION.csv')
  }
  source_names <- c('01_presencias_484_clima_completo_y_folds.csv',
                    '02_presencias_505_sensibilidad_y_folds.csv',
                    paste0('03_fondo_', designs, '.csv'),
                    '04_resumen_diseno_fondos.csv', '06_fondos_md5.csv')
  write_csv(data.frame(archivo = source_names,
                       md5 = unname(tools::md5sum(file.path(source_dir, source_names)))),
            '05_identidad_fuentes_md5.csv')
  if (length(warn_logs)) write_csv(do.call(rbind, warn_logs), '07_avisos.csv')
  if (length(errors)) write_csv(do.call(rbind, errors), '08_errores.csv')
  writeLines(c(
    'NELIMA DORIAE — ETAPA 17: PRIMER AJUSTE EUROPA + ARGENTINA + COLOMBIA.',
    'Fuente: GBIF.org (7 noviembre 2026), https://doi.org/10.15468/dl.vvfj7v',
    paste('ENMeval versión:', v),
    paste('maxnet versión:', as.character(utils::packageVersion('maxnet'))),
    paste('Configuraciones FC:', paste(fc, collapse = ',')),
    paste('Regularización RM:', paste(rm, collapse = ',')),
    paste('Diseños solicitados:', paste(designs, collapse = ', ')),
    'Dataset principal: 484 celdas (450 Europa, 23 Argentina, 11 Colombia).',
    'WorldClim 2.1 5 minutos; BIO1, BIO4, BIO12, BIO15 (SWD, sin ráster en ajuste).',
    'Un registro por celda; 10.000 puntos de fondo por cada diseño.',
    'Evaluación: tres folds definidos por región (dejar una región fuera).',
    'Fondo de validación: SOLO región retenida (validation.bg=partition).',
    'doClamp=TRUE; SWD y AICc/CBI basados en registros y fondo.',
    'Cuidado: 450 vs. 23 vs. 11; los promedios de 3 folds no equivalen a',
    'predicción validada con igual precisión en todas las regiones.',
    'Cuando se excluye Europa del ajuste quedan SOLO 34 celdas para entrenar.',
    'M200 y M500: buffers de accesibilidad EXPLORATORIOS, NO definitivos.',
    'El AICc de diferentes M y esquemas de fondo NO se debe comparar directamente.',
    'No se automatiza una selección definitiva, ni se calcula mapa de idoneidad.',
    'La evaluación intrarregional espacial sigue pendiente para cierre editorial.',
    'No compartir ni publicar el subdirectorio PRIVADO_MODELOS_NO_COMPARTIR.',
    'Tampoco publicar archivos de presencia o fondo de la etapa 16.',
    'Los CSV de resultados y tamaños por fold NO contienen coordenadas.',
    'No se modifica el repositorio GitHub ni se reemplazan modelos anteriores.'
  ), file.path(out, 'LEEME_metodologia_y_limitaciones.txt'))
  writeLines(capture.output(sessionInfo()), file.path(out, 'sessionInfo.txt'))
  finished <- length(tables_summary)
  logit('\nETAPA 17 TERMINADA. Diseños evaluados: ', finished,
        ' / ', length(designs), '.')
  if (length(errors)) logit('Revise 08_errores.csv (', length(errors), ' diseños con errores).')
  logit('Directorio local: ', normalizePath(out, winslash = '/'))
  if (finished > 0L) {
    safe_files <- c('01_resultados_todos_los_modelos.csv',
                    '02_resultados_por_region.csv',
                    '03_tamanos_regionales_entrenamiento_validacion.csv',
                    '04_modelos_ordenados_para_revision_NO_SELECCION.csv',
                    '05_identidad_fuentes_md5.csv',
                    'LEEME_metodologia_y_limitaciones.txt', 'sessionInfo.txt',
                    'log_ejecucion.txt')
    if (file.exists(file.path(out, '07_avisos.csv')))
      safe_files <- c(safe_files, '07_avisos.csv')
    if (file.exists(file.path(out, '08_errores.csv')))
      safe_files <- c(safe_files, '08_errores.csv')
    # El .tar.gz se construye con solo tablas y documentos SIN coordenadas.
    oldwd <- getwd()
    archive <- file.path(out, 'diagnosticos_para_compartir.tar.gz')
    tryCatch({
      setwd(out)
      utils::tar(archive, files = safe_files, compression = 'gzip', tar = 'internal')
    }, finally = setwd(oldwd))
    if (!file.exists(archive) || file.info(archive)$size <= 0)
      stop('Se guardaron los resultados pero no se pudo crear el tar.gz diagnóstico.')
    logit('COMPARTIR SOLO: ', archive)
    cat('\nRESUMEN GENERAL (descriptivo, NO un ranking entre M):\n')
    small <- c('dominio','criterio_fondo','fc','rm', 'auc.val.avg',
               'cbi.val.avg','or.10p.avg','folds_con_auc_y_omision')
    print(all_summary[, intersect(small, names(all_summary)), drop=FALSE],
          row.names=FALSE)
  }
  if (!finished) {
    stop('Ningún diseño se completó. Revisar 08_errores.csv y log_ejecucion.txt.')
  }
})