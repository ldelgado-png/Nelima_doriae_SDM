# Nelima doriae | ETAPA 19 CORREGIDA | Validacion espacial intrarregional (bandas LATITUDINALES)
# Datos: GBIF.org (7 noviembre 2026), https://doi.org/10.15468/dl.vvfj7v
# Usa SOLAMENTE las entradas verificadas de etapas 16 y 18; NO regenera fondos.
# No reemplaza los modelos de etapa 17 ni selecciona modelo definitivo.
# Las particiones de etapa 18 NO tienen un tampon espacial entre bandas.
# CUIDADO: el paquete seguro no incluye IDs, coordenadas ni objetos de modelos.
# Requiere ENMeval 2.0.5-2.x y maxnet. RStudio: abrir Nelima_doriae_SDM.Rproj
# Luego ejecutar: source(file.choose()) y seleccionar este archivo.

local({
  root <- normalizePath(getwd(), winslash = '/', mustWork = TRUE)
  if (!file.exists(file.path(root, 'config.R')))
    stop('Abra primero Nelima_doriae_SDM.Rproj en RStudio.')
  for (pkg in c('ENMeval','maxnet'))
    if (!requireNamespace(pkg, quietly=TRUE))
      stop('Falta ', pkg, '. Instale con install.packages("', pkg, '")')
  enmv <- utils::packageVersion('ENMeval')
  if (enmv < '2.0.5' || enmv >= '3.0.0')
    stop('Se requiere ENMeval 2.0.5-2.x; version local: ', enmv)

  regions <- c('Europa', 'Argentina', 'Colombia')
  preds <- c('bio1', 'bio4', 'bio12', 'bio15')
  choices <- c('M200_proporcional_area','M200_igual_por_region',
               'M500_proporcional_area','M500_igual_por_region')
  designs <- as.character(getOption('nelima.stage19_designs','M200_proporcional_area'))
  if (!length(designs) || anyDuplicated(designs) || !all(designs %in% choices))
    stop('Disenos invalidos: use valores de ',paste(choices,collapse=', '))
  fc <- as.character(getOption('nelima.stage19_fc',c('L','LQ')))
  rm <- as.numeric(getOption('nelima.stage19_rm',c(1,2,4)))
  if (!length(fc) || anyDuplicated(fc) || !all(fc %in% c('L','LQ','H','LQH')) ||
      !length(rm) || anyDuplicated(rm) || any(!is.finite(rm) | rm <= 0))
    stop('Parrilla de FC o RM no valida.')
  save_models <- isTRUE(getOption('nelima.stage19_save_models',TRUE))
  read_csv <- function(path) utils::read.csv(path,check.names=FALSE,
                                stringsAsFactors=FALSE,fileEncoding='UTF-8')
  md5 <- function(path) unname(tools::md5sum(path))
  pick_dirs <- function(prefix, supplied=NULL) {
    if (!is.null(supplied)) return(normalizePath(supplied,winslash='/',mustWork=TRUE))
    x <- list.dirs(file.path(root,'results'),recursive=FALSE,full.names=TRUE)
    x <- x[grepl(paste0('^',prefix,'_[0-9]{8}_[0-9]{6}$'),basename(x))]
    x[order(file.info(x)$mtime,decreasing=TRUE)]
  }
  d18 <- pick_dirs('regional_spatial_folds',
                   getOption('nelima.stage19_stage18_dir',NULL))
  d16 <- pick_dirs('regional_backgrounds',
                   getOption('nelima.stage19_stage16_dir',NULL))
  required18 <- c('03_integridad_entradas_md5.csv',
                  '01_conteos_particiones_intrarregionales.csv',
                  '02_comprobaciones_particiones.csv',
                  file.path('PRIVADO_IDS_CELDAS_NO_COMPARTIR','presencias_folds_latitude.csv'),
                  file.path('PRIVADO_IDS_CELDAS_NO_COMPARTIR',paste0('fondo_',choices,'_folds_latitude.csv')))
  required16 <- c('01_presencias_484_clima_completo_y_folds.csv',
                  '02_presencias_505_sensibilidad_y_folds.csv',
                  paste0('03_fondo_',choices,'.csv'),'06_fondos_md5.csv')
  # Emparejar etapas 16 y 18 por MD5, no solo por fecha de modificacion.
  src16 <- NULL; src18 <- NULL
  for (e18 in d18) {
    if (!all(file.exists(file.path(e18,required18)))) next
    manifest18 <- read_csv(file.path(e18,'03_integridad_entradas_md5.csv'))
    if (!all(c('archivo','md5') %in% names(manifest18)) ||
        anyDuplicated(manifest18$archivo)) next
    for (e16 in d16) {
      if (!all(file.exists(file.path(e16,required16)))) next
      names_check <- c('01_presencias_484_clima_completo_y_folds.csv',
                       paste0('03_fondo_',choices,'.csv'))
      ix <- match(names_check,manifest18$archivo)
      if (anyNA(ix)) next
      if (all(as.character(manifest18$md5[ix]) ==
              unname(tools::md5sum(file.path(e16,names_check))))) {
        src16 <- e16; src18 <- e18; break
      }
    }
    if (!is.null(src16)) break
  }
  if (is.null(src16)) stop(
    'No hay un par de etapas 16/18 completas cuyos MD5 coincidan. ',
    'No modifique las entradas; indique directorios originales con options() si es necesario.')
  cat('Etapa 16: ',src16,'\nEtapa 18: ',src18,'\n',sep='')

  # Segunda auditoria de MD5 contra el manifiesto creado en etapa 16.
  man16 <- read_csv(file.path(src16,'06_fondos_md5.csv'))
  if (!all(c('archivo','md5') %in% names(man16)) || anyDuplicated(man16$archivo))
    stop('Manifiesto 06_fondos_md5.csv invalido.')
  for (f in paste0('03_fondo_',designs,'.csv')) {
    k <- match(f,man16$archivo)
    if (is.na(k) || !identical(md5(file.path(src16,f)),as.character(man16$md5[k])))
      stop('El fondo ha cambiado desde etapa 16: ',f)
  }

  occ <- read_csv(file.path(src16,'01_presencias_484_clima_completo_y_folds.csv'))
  all505 <- read_csv(file.path(src16,'02_presencias_505_sensibilidad_y_folds.csv'))
  needed <- c('cell5_global_id','longitude','latitude','region',preds)
  audit_data <- function(x,label,n) {
    if (!all(needed %in% names(x)) || nrow(x)!=n ||
        anyNA(x$cell5_global_id) || anyDuplicated(x$cell5_global_id) ||
        anyNA(x$region) || any(!x$region %in% regions) ||
        !all(stats::complete.cases(x[,c('longitude','latitude',preds),drop=FALSE])))
      stop('Tabla invalida: ',label)
    for (v in c('longitude','latitude',preds)) {
      if (!is.numeric(x[[v]]) || any(!is.finite(x[[v]])))
        stop('Columna numerica invalida: ',label,' / ',v)
    }
    if (any(abs(x$longitude)>180) || any(abs(x$latitude)>90))
      stop('Coordenadas fuera de rango: ',label)
  }
  audit_data(occ,'presencias',484L)
  audit_data(all505,'presencias_sensibilidad',505L)
  if (!identical(as.integer(table(factor(occ$region,levels=regions))),
                 c(450L,23L,11L)) ||
      !all(occ$cell5_global_id %in% all505$cell5_global_id))
    stop('Presencias primarias o escenarios historicos inconsistentes.')

  # Los folds deben coincidir por ID de celda, no por posicion de fila.
  idchar <- function(x) as.character(x$cell5_global_id)
  read_fold <- function(file,data,label) {
    f <- read_csv(file)
    if (!all(c('cell5_global_id','fold','region') %in% names(f)) ||
        nrow(f)!=nrow(data) || anyNA(f$cell5_global_id) ||
        anyDuplicated(f$cell5_global_id)) stop('Tabla de folds invalida: ',label)
    ix <- match(idchar(data),idchar(f))
    if (anyNA(ix) || any(f$region[ix]!=data$region))
      stop('La correspondencia de IDs o regiones falla en ',label)
    v <- suppressWarnings(as.integer(as.character(f$fold[ix])))
    if (anyNA(v) || any(!v %in% 1:3)) stop('Folds fuera de rango: ',label)
    v
  }
  occ_fold <- read_fold(file.path(src18,'PRIVADO_IDS_CELDAS_NO_COMPARTIR',
                                   'presencias_folds_latitude.csv'),occ,'presencias')
  occ_counts <- table(factor(occ$region,levels=regions),factor(occ_fold,levels=1:3))
  # Comprobar los NUEVE valores en orden de columnas de R (folds 1, 2, 3).
  # `table()` conserva su clase/atributos y `identical()` sobre matrices puede
  # rechazar dos tablas con los mismos recuentos. Convertir a enteros elimina
  # esa diferencia de representacion sin debilitar la comprobacion.
  recuentos_esperados <- c(150L,8L,4L,150L,7L,3L,150L,8L,4L)
  recuentos_observados <- as.integer(occ_counts)
  if (!identical(recuentos_observados,recuentos_esperados)) {
    cat('Presencias observadas por region/fold:\n')
    print(occ_counts)
    cat('Vector esperado (por columnas): ',paste(recuentos_esperados,collapse=', '),'\n',sep='')
    stop('Los tamanos regionales de presencias no coinciden con etapa 18; revisar IDs/folds.')
  }
  cat('Recuentos por region y fold verificados correctamente (484 presencias).\n')
  bgs <- list(); bgfolds <- list(); tab_counts <- list()
  expected_tab <- read_csv(file.path(src18,'01_conteos_particiones_intrarregionales.csv'))
  for (design in designs) {
    bg <- read_csv(file.path(src16,paste0('03_fondo_',design,'.csv')))
    audit_data(bg,paste0('fondo ',design),10000L)
    if (any(bg$cell5_global_id %in% all505$cell5_global_id))
      stop('Hay presencia superpuesta con fondo: ',design)
    bf <- read_fold(file.path(src18,'PRIVADO_IDS_CELDAS_NO_COMPARTIR',
                              paste0('fondo_',design,'_folds_latitude.csv')),
                    bg,paste0('fondo ',design))
    ct <- table(factor(bg$region,levels=regions),factor(bf,levels=1:3))
    if (any(ct<20L)) stop('Fondo regional de validacion demasiado bajo: ',design)
    for (r in regions) for (k in 1:3) {
      ec <- expected_tab[expected_tab$dominio==sub('_.*$','',design) &
                           expected_tab$fondo==sub('^M[0-9]+_','',design) &
                           expected_tab$orientacion=='bandas_latitud' &
                           expected_tab$region==r & expected_tab$fold==k,,drop=FALSE]
      if (nrow(ec)!=1L || ec$presencias_validacion!=occ_counts[r,as.character(k)] ||
          ec$fondo_validacion!=ct[r,as.character(k)])
        stop('La auditoria regional de etapa 18 no coincide: ',design,' ',r,' fold ',k)
    }
    bgs[[design]] <- bg; bgfolds[[design]] <- bf
    tab_counts[[design]] <- data.frame(
      diseno=design,region=rep(regions,each=3),fold=rep(1:3,times=3),
      presencias_validacion=as.vector(t(occ_counts)),
      fondos_validacion=as.vector(t(ct)),stringsAsFactors=FALSE)
  }
  # Recuento seguro antes de correr ENMeval.
  cat('Presencias por region/fold (latitud):\n'); print(occ_counts)
  cat('Validacion segura de fondos e IDs completa.\n')

  stamp <- format(Sys.time(),'%Y%m%d_%H%M%S')
  out <- file.path(root,'results',paste0('spatial_latitude_enmeval_',stamp))
  if (dir.exists(out)) stop('La carpeta de salida ya existe.')
  dir.create(out,recursive=TRUE)
  priv <- file.path(out,'PRIVADO_MODELOS_NO_COMPARTIR')
  if (save_models) dir.create(priv)
  logpath <- file.path(out,'log_etapa19.txt')
  logit <- function(...) {
    x <- paste0(...)
    cat(x,'\n')
    cat(x,'\n',file=logpath,append=TRUE)
  }
  write_csv <- function(x,name) utils::write.csv(x,file.path(out,name),
                                row.names=FALSE,na='',fileEncoding='UTF-8')
  logit('ETAPA 19 | Nelima doriae | ',format(Sys.time(),usetz=TRUE))
  logit('GBIF: https://doi.org/10.15468/dl.vvfj7v')
  logit('ENMeval ',enmv,'; maxnet ',utils::packageVersion('maxnet'))
  logit('Latitud INTRARREGIONAL, 3 folds; validacion.bg=partition; doClamp=TRUE')
  logit('Sin bandas longitudinales por fondo colombiano vacio en fold 2.')
  logit('Bandas sin distancia tampon: validacion exploratoria, no independencia probada.')
  logit('No sobreinterpretar la media por fold, dominada por Europa.')
  logit('Disenos: ',paste(designs,collapse='; '))
  occ_swd <- occ[,c('longitude','latitude',preds),drop=FALSE]
  summary_list <- list(); partition_list <- list(); errors <- list(); notices <- list()
  for (design in designs) {
    bg <- bgs[[design]]
    bgswd <- bg[,c('longitude','latitude',preds),drop=FALSE]
    logit('INICIANDO ',design)
    warnings_here <- character()
    begin <- Sys.time()
    ev <- tryCatch(withCallingHandlers(
      ENMeval::ENMevaluate(
        occs=occ_swd,bg=bgswd,tune.args=list(fc=fc,rm=rm),
        partitions='user',
        user.grp=list(occs.grp=occ_fold,bg.grp=bgfolds[[design]]),
        algorithm='maxnet',
        other.settings=list(validation.bg='partition',pred.type='cloglog',
                            abs.auc.diff=FALSE,addsamplestobackground=TRUE),
        doClamp=TRUE,raster.preds=FALSE,overlap=FALSE,
        parallel=FALSE,quiet=FALSE,taxon.name='Nelima doriae'),
      warning=function(w) {
        warnings_here <<- c(warnings_here,conditionMessage(w))
        invokeRestart('muffleWarning')
      }),error=function(e) {
        errors[[design]] <<- data.frame(diseno=design,error=conditionMessage(e))
        NULL
      })
    if (length(warnings_here)) notices[[design]] <- data.frame(
      diseno=design,aviso=unique(warnings_here),stringsAsFactors=FALSE)
    if (is.null(ev)) {logit('FALLO ',design); next}
    summary <- as.data.frame(ENMeval::eval.results(ev))
    parts <- as.data.frame(ENMeval::eval.results.partitions(ev))
    required_sum <- c('tune.args','fc','rm','or.10p.avg','auc.val.avg','AICc','ncoef')
    required_part <- c('tune.args','fold','auc.val','or.10p')
    if (!all(required_sum %in% names(summary)) ||
        !all(required_part %in% names(parts)) ||
        nrow(summary)!=length(fc)*length(rm)) {
      errors[[design]] <- data.frame(diseno=design,
                  error='Columnas o numero de modelos inesperados.');
      logit('SALIDA INCOMPLETA ',design); next
    }
    parts$fold <- suppressWarnings(as.integer(as.character(parts$fold)))
    if (anyNA(parts$fold) || any(!parts$fold %in% 1:3) ||
        nrow(parts)!=3*nrow(summary) ||
        anyDuplicated(paste(parts$tune.args,parts$fold))) {
      errors[[design]] <- data.frame(diseno=design,error='Folds inesperados.');
      logit('SALIDA POR FOLD INCOMPLETA ',design); next
    }
    summary$diseno <- design
    summary$orientacion <- 'bandas_latitud'
    summary$folds_evaluables <- vapply(summary$tune.args,function(t) {
      v <- parts[parts$tune.args==t,,drop=FALSE]
      sum(is.finite(v$auc.val) & is.finite(v$or.10p))
    },integer(1))
    summary$evaluacion_completa <- summary$folds_evaluables==3L
    summary$omision_media_hasta_10pct <- is.finite(summary$or.10p.avg) &
      summary$or.10p.avg<=0.10
    summary$AICc_comparable <- 'Solo dentro de un mismo diseno'
    parts$diseno <- design
    parts$orientacion <- 'bandas_latitud'
    parts$n_presencias_validacion <- as.integer(colSums(occ_counts))[parts$fold]
    parts$n_fondo_validacion <- as.integer(tabulate(bgfolds[[design]],nbins=3))[parts$fold]
    # Este resultado mezcla regiones: NO equivale a una metrica por pais.
    parts$advertencia <- 'fold multirregional; Europa domina numero de presencias'
    summary_list[[design]] <- summary; partition_list[[design]] <- parts
    write_csv(summary,paste0('diseno_',design,'_resumen.csv'))
    write_csv(parts,paste0('diseno_',design,'_folds.csv'))
    if (save_models) saveRDS(ev,file.path(priv,paste0('ENMevaluation_',design,'.rds')))
    logit('COMPLETADO ',design,' | ',nrow(summary),' modelos, ',nrow(parts),
          ' evaluaciones; minutos: ',round(as.numeric(difftime(Sys.time(),begin,units='mins')),2))
  }
  if (length(summary_list)) {
    alls <- do.call(rbind,summary_list); allp <- do.call(rbind,partition_list)
    rownames(alls) <- NULL; rownames(allp) <- NULL
    write_csv(alls,'01_resultados_espaciales_por_modelo.csv')
    write_csv(allp,'02_resultados_espaciales_por_fold.csv')
  }
  write_csv(do.call(rbind,tab_counts),'03_comprobaciones_fold_region.csv')
  fpaths <- c(file.path(src16,'01_presencias_484_clima_completo_y_folds.csv'),
              file.path(src16,paste0('03_fondo_',designs,'.csv')),
              file.path(src18,'03_integridad_entradas_md5.csv'),
              file.path(src18,'01_conteos_particiones_intrarregionales.csv'))
  write_csv(data.frame(archivo=basename(fpaths),md5=unname(tools::md5sum(fpaths))),
            '04_fuentes_md5.csv')
  if (length(notices)) write_csv(do.call(rbind,notices),'05_avisos.csv')
  if (length(errors)) write_csv(do.call(rbind,errors),'06_errores.csv')
  notes <- c('Nelima doriae, ETAPA 19. GBIF.org (2026), DOI: 10.15468/dl.vvfj7v',
             paste('ENMeval:',enmv,' / maxnet:',utils::packageVersion('maxnet')),
             paste('Disenos ejecutados:',paste(designs,collapse=', ')),
             '484 celdas: Europa 450; Argentina 23; Colombia 11.',
             'Tres bandas LATITUDINALES en CADA region; fold=union de tres bandas.',
             'Presencias por fold: 162,160,162; Colombia por fold: 4,3,4.',
             'No hay distancia de exclusión/tampon; validacion espacial exploratoria.',
             'Las metricas por fold son multirregionales y pueden ocultar errores sudamericanos.',
             'No comparar AICc entre fondos o dominios; tampoco medias de AUC entre diseños como prueba biogeografica.',
             'Mantener evaluacion leave-one-region-out de etapa 17 como diagnostico separado.',
             'AICc y CBI con datos SWD dependen del fondo usado; no se utilizaron raster completos para estas metricas.',
             'No se selecciono modelo definitivo ni se produjeron mapas o proyecciones.',
             'Los RDS locales guardados contienen datos que NO se deben compartir.',
             if (length(errors)) 'ATENCION: hay errores; revisar 06_errores.csv.' else
               'Sin errores registrados para los diseños completados.')
  writeLines(notes,file.path(out,'LEEME.txt'),useBytes=TRUE)
  writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
  safe <- c(if(length(summary_list)) c('01_resultados_espaciales_por_modelo.csv',
                  '02_resultados_espaciales_por_fold.csv') else character(),
            '03_comprobaciones_fold_region.csv','04_fuentes_md5.csv',
            if(length(notices)) '05_avisos.csv',
            if(length(errors)) '06_errores.csv','LEEME.txt','sessionInfo.txt')
  old <- getwd()
  tryCatch({setwd(out);utils::tar('diagnosticos_espaciales_etapa19.tar.gz',
                                files=safe,compression='gzip',tar='internal')},
           finally=setwd(old))
  cat('\nETAPA 19 TERMINADA. Resultados en: ',out,'\n',sep='')
  cat('Para compartir: ',file.path(out,'diagnosticos_espaciales_etapa19.tar.gz'),'\n',sep='')
  if (length(errors)) cat('IMPORTANTE: revisar ',length(errors),' errores.\n')
})