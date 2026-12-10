# Nelima doriae | ETAPA 21 | Novedad climatica de presencias retenidas y omision regional
# Fuente formal: GBIF.org (7 Nov 2026), https://doi.org/10.15468/dl.vvfj7v
# Usa entradas intactas de etapas 16/18 y reproduce etapa 19 y etapa 20.
# SOLO L/RM1, cuatro disenos. Reajusta con ENMeval para asociar errores a CLIMA real
# de cada presencia; los resultados COMPARTIBLES son exclusivamente agregados.
# No estima MESS ni MOP. El rango min-max es un indicador UNIVARIADO descriptivo.
# Distancia multivariada: vecino climatico mas cercano entre PRESENCIAS de entrenamiento,
# en unidades de desviacion tipica del clima de entrenamiento (no MOP).
# No publica coordenadas, IDs ni predicciones por localidad. No selecciona modelo final.
# Abrir Nelima_doriae_SDM.Rproj; source(file.choose()); elegir este archivo.

local({
  root <- normalizePath(getwd(), winslash='/', mustWork=TRUE)
  if (!file.exists(file.path(root,'config.R')))
    stop('Abra Nelima_doriae_SDM.Rproj antes de ejecutar.')
  for (pkg in c('ENMeval','maxnet'))
    if (!requireNamespace(pkg,quietly=TRUE)) stop('Falta ',pkg)
  v <- utils::packageVersion('ENMeval')
  if (v < '2.0.5' || v >= '3.0.0')
    stop('Requiere ENMeval 2.0.5-2.x, version: ',as.character(v))

  regs <- c('Europa','Argentina','Colombia')
  preds <- c('bio1','bio4','bio12','bio15')
  choices <- c('M200_proporcional_area','M200_igual_por_region',
               'M500_proporcional_area','M500_igual_por_region')
  designs <- getOption('nelima.stage21_designs',choices)
  if (!is.character(designs) || !length(designs) || anyDuplicated(designs) ||
      !all(designs %in% choices)) stop('Disenos no validos.')
  rd <- function(f) utils::read.csv(f, check.names=FALSE,
                 stringsAsFactors=FALSE,fileEncoding='UTF-8')
  wcsv <- function(x,file,out) utils::write.csv(x,file.path(out,file),
                 row.names=FALSE,na='',fileEncoding='UTF-8')
  md5 <- function(f) unname(tools::md5sum(f))
  list_run <- function(prefix) {
    folders <- list.dirs(file.path(root,'results'),recursive=FALSE,full.names=TRUE)
    folders <- folders[grepl(paste0('^',prefix,'_[0-9]{8}_[0-9]{6}$'),basename(folders))]
    folders[order(file.info(folders)$mtime,decreasing=TRUE)]
  }
  d16s <- list_run('regional_backgrounds')
  d18s <- list_run('regional_spatial_folds')
  d19s <- list_run('spatial_latitude_enmeval')
  d20s <- list_run('regional_fold_omission')
  if (!length(d16s) || !length(d18s) || !length(d19s) || !length(d20s))
    stop('Se necesitan los resultados LOCALES originales de etapas 16, 18, 19 y 20.')

  # Emparejar 16/18 contra el manifiesto inmutable de etapa 18.
  base_names <- c('01_presencias_484_clima_completo_y_folds.csv',
                  paste0('03_fondo_',choices,'.csv'))
  d16 <- d18 <- NULL
  for (a18 in d18s) {
    f <- file.path(a18,'03_integridad_entradas_md5.csv')
    if (!file.exists(f)) next
    m <- rd(f)
    if (!all(c('archivo','md5') %in% names(m)) || anyDuplicated(m$archivo)) next
    idx <- match(base_names,m$archivo)
    if (anyNA(idx)) next
    for (a16 in d16s) {
      pp <- file.path(a16,base_names)
      if (all(file.exists(pp)) &&
          identical(unname(tools::md5sum(pp)),as.character(m$md5[idx]))) {
        d16 <- a16; d18 <- a18; break
      }
    }
    if (!is.null(d16)) break
  }
  if (is.null(d16)) stop('No hay pareja 16/18 compatible por MD5.')
  occfile <- file.path(d16,base_names[1])
  occ <- rd(occfile)
  needed <- c('cell5_global_id','region','longitude','latitude',preds)
  if (!all(needed %in% names(occ)) || nrow(occ)!=484L ||
      anyDuplicated(occ$cell5_global_id) || anyNA(occ$cell5_global_id) ||
      anyNA(occ[,needed,drop=FALSE]) ||
      !all(occ$region %in% regs) ||
      !identical(as.integer(table(factor(occ$region,levels=regs))),c(450L,23L,11L)))
    stop('Las presencias no concuerdan con las etapas anteriores.')
  for (p in c('longitude','latitude',preds))
    if (!is.numeric(occ[[p]]) || any(!is.finite(occ[[p]]))) stop('Columna invalida: ',p)

  # Unir IDs de celdas y grupos por contenido (no por orden de las filas).
  lookup_fold <- function(path,data) {
    if (!file.exists(path)) stop('No existe: ',path)
    folds <- rd(path)
    if (!all(c('cell5_global_id','fold','region') %in% names(folds)) ||
        nrow(folds)!=nrow(data) || anyDuplicated(folds$cell5_global_id))
      stop('Folds con IDs no unicos o filas incompletas.')
    idx <- match(as.character(data$cell5_global_id),as.character(folds$cell5_global_id))
    if (anyNA(idx) || any(folds$region[idx] != data$region))
      stop('IDs/regiones de folds incompatibles.')
    z <- suppressWarnings(as.integer(as.character(folds$fold[idx])))
    if (anyNA(z) || any(!z %in% 1:3)) stop('Folds invalidos.')
    z
  }
  of <- lookup_fold(file.path(d18,'PRIVADO_IDS_CELDAS_NO_COMPARTIR',
                       'presencias_folds_latitude.csv'),occ)
  if (!identical(as.integer(table(factor(occ$region,levels=regs),
                                   factor(of,levels=1:3))),
                 c(150L,8L,4L,150L,7L,3L,150L,8L,4L)))
    stop('Recuento de presencias por region/fold inesperado.')

  # Buscar por cada diseno la validacion de etapa 19 y las omisiones de etapa 20.
  refs19 <- list()
  for (design in designs) {
    bgfile <- file.path(d16,paste0('03_fondo_',design,'.csv'))
    matched <- NULL
    for (a19 in d19s) {
      manfile <- file.path(a19,'04_fuentes_md5.csv')
      f <- file.path(a19,paste0('diseno_',design,'_folds.csv'))
      if (!file.exists(manfile) || !file.exists(f)) next
      m <- rd(manfile)
      if (!all(c('archivo','md5') %in% names(m))) next
      ix <- match(c(basename(occfile),basename(bgfile)),m$archivo)
      if (anyNA(ix) || !identical(as.character(m$md5[ix]),
                     unname(tools::md5sum(c(occfile,bgfile))))) next
      tab <- rd(f)
      if (!all(c('tune.args','fold','or.10p') %in% names(tab))) next
      tab <- tab[tab$tune.args=='fc.L_rm.1',,drop=FALSE]
      if (nrow(tab)!=3 || anyDuplicated(tab$fold) ||
          !identical(sort(as.integer(as.character(tab$fold))),1:3)) next
      matched <- tab[match(1:3,as.integer(as.character(tab$fold))),,drop=FALSE]
      break
    }
    if (is.null(matched)) stop('No hay referencia etapa 19 para ',design)
    refs19[[design]] <- matched
  }

  # Emparejar etapa 20 con archivos de entrada por MD5, sin mezclar ejecuciones.
  ref20 <- NULL
  for (a20 in d20s) {
    p <- file.path(a20,'01_omision_por_region_y_fold_L_RM1.csv')
    mf <- file.path(a20,'04_fuentes_md5.csv')
    if (!file.exists(p) || !file.exists(mf)) next
    m <- rd(mf)
    expected <- c(occfile,file.path(d16,paste0('03_fondo_',designs,'.csv')))
    j <- match(basename(expected),m$archivo)
    if (anyNA(j) || !identical(as.character(m$md5[j]),unname(tools::md5sum(expected)))) next
    temp <- rd(p)
    if (!all(c('diseno','fold','region','omitidas','presencias_validacion') %in% names(temp))) next
    if (all(designs %in% temp$diseno)) {
      ref20 <- temp; break
    }
  }
  if (is.null(ref20)) stop('No hay auditoria etapa 20 compatible por MD5.')

  out <- file.path(root,'results',paste0('climate_novelty_omission_',
                                          format(Sys.time(),'%Y%m%d_%H%M%S')))
  if (dir.exists(out)) stop('La carpeta de resultados ya existe.')
  dir.create(out,recursive=TRUE)
  all_rows <- list(); all_vars <- list(); all_checks <- list()
  # Distancia DESCRIPTIVA al vecino mas cercano, estandarizada sobre TODO
  # el ambiente de entrenamiento del fold. No equivale a MOP ni a MESS.
  nearest_distance <- function(x,train_occ,train_env) {
    scale_sd <- vapply(train_env,stats::sd,numeric(1))
    if (any(!is.finite(scale_sd) | scale_sd<=0))
      stop('Desviacion tipica climatica nula o no finita.')
    center <- vapply(train_env,mean,numeric(1))
    tr <- sweep(sweep(as.matrix(train_occ),2,center,'-'),2,scale_sd,'/')
    va <- sweep(sweep(as.matrix(x),2,center,'-'),2,scale_sd,'/')
    vapply(seq_len(nrow(va)),function(i) {
      delta <- sweep(tr,2,va[i,],'-')
      sqrt(min(rowSums(delta*delta)))
    },numeric(1))
  }
  matrix_match <- function(a,b) {
    is.matrix(a) && is.matrix(b) && identical(dim(a),dim(b)) &&
      isTRUE(all.equal(unname(a),unname(b),tolerance=1e-7,check.attributes=FALSE))
  }
  median_safe <- function(x) if (length(x)>=3L) stats::median(x) else NA_real_
  set.seed(20261107)
  for (design in designs) {
    message('\nEtapa 21: ',design, ' | L/RM1')
    bgfile <- file.path(d16,paste0('03_fondo_',design,'.csv'))
    bg <- rd(bgfile)
    if (!all(needed %in% names(bg)) || nrow(bg)!=10000L ||
        anyNA(bg[,needed,drop=FALSE]) || anyDuplicated(bg$cell5_global_id) ||
        any(!bg$region %in% regs) ||
        !all(vapply(bg[,c('longitude','latitude',preds),drop=FALSE],
                    function(v) is.numeric(v) && all(is.finite(v)),logical(1))))
      stop('Fondo no valido: ',design)
    bf <- lookup_fold(file.path(d18,'PRIVADO_IDS_CELDAS_NO_COMPARTIR',
                              paste0('fondo_',design,'_folds_latitude.csv')),bg)
    expected_climate <- lapply(1:3,function(k)
      as.matrix(occ[of==k,preds,drop=FALSE]))
    expected_clamped <- lapply(1:3,function(k) {
      train <- rbind(occ[of!=k,preds,drop=FALSE],bg[bf!=k,preds,drop=FALSE])
      lo <- vapply(train,min,numeric(1)); hi <- vapply(train,max,numeric(1))
      x <- expected_climate[[k]]
      for (j in seq_along(preds)) x[,j] <- pmax(lo[j],pmin(hi[j],x[,j]))
      x
    })
    expected_clamped_occ_only <- lapply(1:3,function(k) {
      train <- occ[of!=k,preds,drop=FALSE]
      lo <- vapply(train,min,numeric(1)); hi <- vapply(train,max,numeric(1))
      x <- expected_climate[[k]]
      for (j in seq_along(preds)) x[,j] <- pmax(lo[j],pmin(hi[j],x[,j]))
      x
    })
    fold_reg <- list(); fold_vars <- list()
    callback <- function(vars) {
      if (!all(preds %in% names(vars$occs.val.z))) stop('Predictores ausentes en callback.')
      z <- as.matrix(vars$occs.val.z[,preds,drop=FALSE])
      matches <- which(vapply(1:3,function(k)
        matrix_match(z,expected_climate[[k]]) ||
        matrix_match(z,expected_clamped[[k]]) ||
        matrix_match(z,expected_clamped_occ_only[[k]]),logical(1)))
      if (length(matches)!=1L) stop('No se pudo identificar el fold de forma univoca.')
      k <- matches[1]
      raw <- expected_climate[[k]] # SIN clamping; critico para medir novedad
      tr_occ <- occ[of!=k,preds,drop=FALSE]
      tr_bg <- bg[bf!=k,preds,drop=FALSE]
      tr_env <- rbind(tr_occ,tr_bg)
      outside <- function(ref) {
        lo <- vapply(ref,min,numeric(1))
        hi <- vapply(ref,max,numeric(1))
        a <- sweep(raw,2,lo,'<') | sweep(raw,2,hi,'>')
        colnames(a) <- preds
        a
      }
      outside_env <- outside(tr_env)
      outside_occ <- outside(tr_occ)
      any_env <- rowSums(outside_env)>0L
      any_occ <- rowSums(outside_occ)>0L
      dist <- nearest_distance(raw,tr_occ,tr_env)
      predictions <- as.numeric(vars$occs.val.pred)
      tr_pred <- as.numeric(vars$occs.train.pred)
      if (length(predictions)!=nrow(raw) || !all(is.finite(predictions)) ||
          !length(tr_pred) || any(!is.finite(tr_pred)))
        stop('Predicciones de ENMeval no validas.')
      nt <- length(tr_pred)
      ind <- if (nt<10L) floor(nt*.9) else ceiling(nt*.9)
      if (ind<1L) stop('Indice de percentil 10 invalido.')
      threshold <- rev(sort(tr_pred))[ind]
      target <- as.numeric(refs19[[design]]$or.10p[as.integer(
                 as.character(refs19[[design]]$fold))==k])
      omit_lt <- predictions<threshold
      omit_le <- predictions<=threshold
      if (length(target)!=1L || !is.finite(target)) stop('Referencia etapa19 ausente.')
      if (abs(mean(omit_lt)-target)<1e-9) {
        omitted <- omit_lt; rule <- '<'
      } else if (abs(mean(omit_le)-target)<1e-9) {
        omitted <- omit_le; rule <- '<='
      } else {
        stop('No reproduce omision etapa19 en ',design,' fold ',k)
      }
      rg <- occ$region[of==k]
      for (r in regs) {
        ids <- which(rg==r)
        n <- length(ids); o <- sum(omitted[ids]); ex_env <- sum(any_env[ids]);
        ex_occ <- sum(any_occ[ids])
        fold_reg[[length(fold_reg)+1L]] <<- data.frame(
          diseno=design,fold=k,region=r,validacion=n,omitidas=o,
          fuera_rango_ambiente=ex_env,fuera_rango_presencias=ex_occ,
          omitidas_fuera_rango_ambiente=sum(omitted[ids] & any_env[ids]),
          omitidas_dentro_rango_ambiente=sum(omitted[ids] & !any_env[ids]),
          omitidas_fuera_rango_presencias=sum(omitted[ids] & any_occ[ids]),
          retenidas_fuera_rango_ambiente=sum(!omitted[ids] & any_env[ids]),
          mediana_distancia_todas=median_safe(dist[ids]),
          mediana_distancia_omitidas=median_safe(dist[ids[omitted[ids]]]),
          mediana_distancia_retenidas=median_safe(dist[ids[!omitted[ids]]]),
          umbral_10p=threshold,regla=rule)
        for (p in preds) {
          fold_vars[[length(fold_vars)+1L]] <<- data.frame(
            diseno=design,fold=k,region=r,predictor=p,validacion=n,
            fuera_rango_ambiente=sum(outside_env[ids,p]),
            fuera_rango_presencias=sum(outside_occ[ids,p]),
            omitidas_fuera_rango_ambiente=sum(omitted[ids] & outside_env[ids,p]),
            omitidas_fuera_rango_presencias=sum(omitted[ids] & outside_occ[ids,p]))
        }
      }
      return(data.frame(control_etapa21=1))
    }
    ev <- ENMeval::ENMevaluate(
      occs=occ[,c('longitude','latitude',preds),drop=FALSE],
      bg=bg[,c('longitude','latitude',preds),drop=FALSE],
      tune.args=list(fc='L',rm=1),partitions='user',
      user.grp=list(occs.grp=of,bg.grp=bf),algorithm='maxnet',
      other.settings=list(validation.bg='partition',pred.type='cloglog',
                          abs.auc.diff=FALSE,addsamplestobackground=TRUE),
      doClamp=TRUE,raster.preds=FALSE,overlap=FALSE,
      user.eval=callback,parallel=FALSE,quiet=TRUE,taxon.name='Nelima doriae')
    if (length(fold_reg)!=9L || length(fold_vars)!=36L)
      stop('El callback no produjo 3 folds x 3 regiones por diseno: ',design)
    x <- do.call(rbind,fold_reg)
    if (anyDuplicated(x[,c('diseno','fold','region')])) stop('Folds duplicados.')
    previous <- ref20[ref20$diseno==design,,drop=FALSE]
    ix <- match(paste(x$fold,x$region),paste(previous$fold,previous$region))
    if (length(ix)!=9L || anyNA(ix) ||
        !identical(as.integer(x$validacion),as.integer(previous$presencias_validacion[ix])) ||
        !identical(as.integer(x$omitidas),as.integer(previous$omitidas[ix])))
      stop('No se reproducen los recuentos de etapa 20 para ',design)
    pp <- as.data.frame(ENMeval::eval.results.partitions(ev))
    pp <- pp[pp$tune.args=='fc.L_rm.1',,drop=FALSE]
    if (nrow(pp)!=3L) stop('No hay tres particiones nuevas ENMeval.')
    pp <- pp[match(1:3,as.integer(as.character(pp$fold))),,drop=FALSE]
    checks <- do.call(rbind,lapply(1:3,function(k) {
      z <- x[x$fold==k,,drop=FALSE]
      n <- sum(z$validacion); om <- sum(z$omitidas)
      data.frame(diseno=design,fold=k,n_presencias=n,omitidas=om,
        fraccion=om/n,or_enmeval_nueva=as.numeric(pp$or.10p[k]),
        or_enmeval_etapa19=as.numeric(refs19[[design]]$or.10p[k]),
        coincide=abs(om/n-as.numeric(pp$or.10p[k]))<1e-9 &&
          abs(om/n-as.numeric(refs19[[design]]$or.10p[k]))<1e-9)
    }))
    if (!all(checks$coincide)) stop('La etapa21 no reproduce las omisiones de etapa19.')
    all_rows[[design]] <- x
    all_vars[[design]] <- do.call(rbind,fold_vars)
    all_checks[[design]] <- checks
    message('Reproduccion validada: ',design, ' | ', paste(checks$omitidas,collapse='/'))
    rm(ev)
  }
  all <- do.call(rbind,all_rows)
  vars <- do.call(rbind,all_vars)
  checks <- do.call(rbind,all_checks)
  count_cols <- c('validacion','omitidas','fuera_rango_ambiente',
     'fuera_rango_presencias','omitidas_fuera_rango_ambiente',
     'omitidas_dentro_rango_ambiente','omitidas_fuera_rango_presencias',
     'retenidas_fuera_rango_ambiente')
  pooled <- stats::aggregate(all[,count_cols,drop=FALSE],
              by=all[,c('diseno','region'),drop=FALSE],FUN=sum)
  pooled$omision <- pooled$omitidas/pooled$validacion
  pooled$fraccion_fuera_ambiente <- pooled$fuera_rango_ambiente/pooled$validacion
  pooled$fraccion_fuera_presencias <- pooled$fuera_rango_presencias/pooled$validacion
  vcols <- c('validacion','fuera_rango_ambiente','fuera_rango_presencias',
             'omitidas_fuera_rango_ambiente','omitidas_fuera_rango_presencias')
  vpooled <- stats::aggregate(vars[,vcols,drop=FALSE],
              by=vars[,c('diseno','region','predictor'),drop=FALSE],FUN=sum)
  if (!all(checks$coincide) || nrow(all)!=9L*length(designs) ||
      nrow(vars)!=36L*length(designs) ||
      any(all$omitidas != all$omitidas_fuera_rango_ambiente +
                           all$omitidas_dentro_rango_ambiente))
    stop('Comprobaciones finales fallidas. No se emitira paquete.')
  wcsv(all,'01_omision_y_rango_por_region_fold.csv',out)
  wcsv(pooled,'02_agregado_omision_y_novedad_por_region.csv',out)
  wcsv(vars,'03_variables_fuera_rango_por_region_fold.csv',out)
  wcsv(vpooled,'04_variables_fuera_rango_agregadas.csv',out)
  wcsv(checks,'05_reproduccion_etapas19_y20.csv',out)
  paths <- unique(c(occfile,file.path(d16,paste0('03_fondo_',designs,'.csv')),
                    file.path(d18,'01_conteos_particiones_intrarregionales.csv')))
  wcsv(data.frame(archivo=basename(paths),md5=unname(tools::md5sum(paths))),
       '06_fuentes_md5.csv',out)
  writeLines(c(
    'Nelima doriae | ETAPA 21 | Novedad climatica descriptiva en validacion latitudinal',
    'DOI: https://doi.org/10.15468/dl.vvfj7v',
    'Se reproducen etapas 19 y 20 antes de escribir resultados.',
    'Comparaciones para cada fold con rangos min/max de (i) PRESENCIAS de entrenamiento',
    'y (ii) PRESENCIAS + FONDO del entrenamiento; no usar fondo de validacion.',
    'El indicador fuera_rango es UNIVARIADO; no equivale a MESS ni a MOP.',
    'Distancia descriptiva: vecino mas cercano entre presencias de entrenamiento',
    'en clima estandarizado con las desviaciones tipicas de ambiente de entrenamiento.',
    'Distancias medianas solo si n>=3 para evitar resúmenes de uno o dos individuos.',
    'Las omisiones no prueban causalidad ambiental, ni validan un modelo final.',
    'Se exportan SOLO agregados. Ninguna coordenada o ID se incluye en el archivo.',
    'Bandas sin separacion espacial de seguridad; resultados exploratorios.',
    paste('R:',R.version.string),paste('ENMeval:',as.character(v))
  ),file.path(out,'LEEME.txt'))
  writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
  pkg <- 'diagnosticos_novedad_etapa21.tar.gz'
  deliver <- c('01_omision_y_rango_por_region_fold.csv',
               '02_agregado_omision_y_novedad_por_region.csv',
               '03_variables_fuera_rango_por_region_fold.csv',
               '04_variables_fuera_rango_agregadas.csv',
               '05_reproduccion_etapas19_y20.csv','06_fuentes_md5.csv',
               'LEEME.txt','sessionInfo.txt')
  old <- getwd()
  tryCatch({setwd(out);utils::tar(pkg,files=deliver,compression='gzip',tar='internal')},
           finally=setwd(old))
  stopifnot(file.exists(file.path(out,pkg)),
            is.finite(file.info(file.path(out,pkg))$size),
            file.info(file.path(out,pkg))$size>0)
  cat('\nETAPA 21 COMPLETADA. Diagnosticos agregados y sin coordenadas.\n')
  print(pooled[,c('diseno','region','validacion','omitidas',
                   'fuera_rango_ambiente','omitidas_fuera_rango_ambiente')],
        row.names=FALSE)
  cat('Compartir: ',file.path(out,pkg),'\n',sep='')
})