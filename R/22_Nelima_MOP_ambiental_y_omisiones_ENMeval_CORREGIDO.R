# Nelima doriae | ETAPA 22 | MOP formal sobre presencias de validacion
# Analisis adicional: distancia MOP (media de 1% de referencias mas proximas)
# entre las condiciones ambientales de ENTRENAMIENTO y las presencias de VALIDACION.
# Desagregacion por region y fold; compara distancias de omitidas y retenidas.
# No es una prueba causal ni seleccion automatica de modelo. No comparte coordenadas.
# Fuente formal: GBIF.org (7 Nov 2026), https://doi.org/10.15468/dl.vvfj7v
# Usa entradas intactas de etapas 16/18 y reproduce etapa 19 y etapa 20.
# SOLO L/RM1, cuatro disenos. Reajusta con ENMeval para asociar errores a CLIMA real
# de cada presencia; los resultados COMPARTIBLES son exclusivamente agregados.
# Calcula MOP usando mop >= 0.1.4, siguiendo Owens et al. (2013).
# La referencia incluye SOLO presencias y fondos de entrenamiento por fold.
# MOP puede detectar disimilitud multivariada dentro del rango univariado.
# Distancia multivariada: vecino climatico mas cercano entre PRESENCIAS de entrenamiento,
# en unidades de desviacion tipica del clima de entrenamiento (no MOP).
# No publica coordenadas, IDs ni predicciones por localidad. No selecciona modelo final.
# Abrir Nelima_doriae_SDM.Rproj; source(file.choose()); elegir este archivo.

local({
  root <- normalizePath(getwd(), winslash='/', mustWork=TRUE)
  if (!file.exists(file.path(root,'config.R')))
    stop('Abra Nelima_doriae_SDM.Rproj antes de ejecutar.')
  for (pkg in c('ENMeval','maxnet','mop'))
    if (!requireNamespace(pkg,quietly=TRUE)) stop('Falta ',pkg)
  v <- utils::packageVersion('ENMeval')
  if (v < '2.0.5' || v >= '3.0.0')
    stop('Requiere ENMeval 2.0.5-2.x, version: ',as.character(v))

  if (utils::packageVersion('mop') < '0.1.4')
    stop('Se necesita mop >= 0.1.4. Instale: install.packages("mop")')
  regs <- c('Europa','Argentina','Colombia')
  preds <- c('bio1','bio4','bio12','bio15')
  choices <- c('M200_proporcional_area','M200_igual_por_region',
               'M500_proporcional_area','M500_igual_por_region')
  designs <- getOption('nelima.stage22_designs',choices)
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

  out <- file.path(root, 'results', paste0(
    'validation_mop_distances_',
    format(Sys.time(), '%Y%m%d_%H%M%S')
  ))
  if (dir.exists(out)) stop('La carpeta de resultados ya existe.')
  dir.create(out,recursive=TRUE)
  all_rows <- list(); all_vars <- list(); all_checks <- list(); all_cases <- list()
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
    message('\nEtapa 22: ',design, ' | L/RM1')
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
    fold_reg <- list(); fold_vars <- list(); fold_cases <- list()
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
      # MOP formal. El entorno de referencia (m) es entrenamiento, NUNCA validacion.
      # percentage=1: promedio de las distancias al 1% de los climas de
      # referencia mas proximos, no distancia de un unico vecino.
      mopres <- mop::mop(
        m=as.matrix(tr_env[,preds,drop=FALSE]),
        g=raw, type='basic', calculate_distance=TRUE,
        where_distance='all', distance='euclidean',
        scale=TRUE, center=TRUE, percentage=1,
        rescale_distance=FALSE, parallel=FALSE, progress_bar=FALSE
      )
      mopdist <- as.numeric(mopres$mop_distances)
      mopflag <- !is.na(as.numeric(mopres$mop_basic))
      if (length(mopdist)!=nrow(raw) || any(!is.finite(mopdist)) ||
          any(mopdist<0) || length(mopflag)!=nrow(raw) ||
          anyNA(mopflag) || any(mopflag != any_env))
        stop('MOP no valido, o bandera estricta distinta del rango comprobado: ',
             design,' fold ',k)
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
      # Se guardan casos temporalmente EN MEMORIA para resumir correctamente
      # las medianas combinadas; no se exportan filas por localidad.
      fold_cases[[length(fold_cases)+1L]] <<- data.frame(
        diseno=design,fold=k,region=rg,omitida=omitted,
        mop_dist=mopdist,dist_presencias=dist,
        fuera_ambiente=any_env,fuera_presencias=any_occ,
        margen_cloglog=predictions-threshold
      )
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
          mediana_mop_todas=median_safe(mopdist[ids]),
          mediana_mop_omitidas=median_safe(mopdist[ids[omitted[ids]]]),
          mediana_mop_retenidas=median_safe(mopdist[ids[!omitted[ids]]]),
          estricto_mop=sum(mopflag[ids]),
          omitidas_estricto_mop=sum(mopflag[ids] & omitted[ids]),
          mediana_margen_omitidas=median_safe((predictions-threshold)[ids[omitted[ids]]]),
          mediana_margen_retenidas=median_safe((predictions-threshold)[ids[!omitted[ids]]]),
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
      return(data.frame(control_etapa22=1))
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
    if (!all(checks$coincide)) stop('La etapa22 no reproduce las omisiones de etapa19.')
    all_rows[[design]] <- x
    all_vars[[design]] <- do.call(rbind,fold_vars)
    all_checks[[design]] <- checks
    all_cases[[design]] <- do.call(rbind,fold_cases)
    message('Reproduccion validada: ',design, ' | ', paste(checks$omitidas,collapse='/'))
    rm(ev)
  }
  all <- do.call(rbind,all_rows)
  vars <- do.call(rbind,all_vars)
  checks <- do.call(rbind,all_checks)
  cases <- do.call(rbind,all_cases)
  if (nrow(cases)!=484L*length(designs) || anyNA(cases))
    stop('Casos internos de MOP incompletos.')
  # Medianas correctamente calculadas a partir de las observaciones, no
  # como promedios de las medianas de los folds.
  mop_reg <- do.call(rbind,lapply(split(cases,list(cases$diseno,cases$region),
                                     drop=TRUE),function(z) {
    omitted <- z$omitida
    data.frame(diseno=z$diseno[1],region=z$region[1],
      evaluadas=nrow(z),omitidas=sum(omitted),
      mediana_mop_omitidas=median_safe(z$mop_dist[omitted]),
      mediana_mop_retenidas=median_safe(z$mop_dist[!omitted]),
      mediana_mop_todas=median_safe(z$mop_dist),
      mediana_margen_omitidas=median_safe(z$margen_cloglog[omitted]),
      mediana_margen_retenidas=median_safe(z$margen_cloglog[!omitted]),
      estrictas=sum(z$fuera_ambiente),
      omitidas_estrictas=sum(z$fuera_ambiente & omitted)
    )
  }))
  if (nrow(mop_reg)!=3L*length(designs)) stop('Resumen MOP incompleto.')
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
  wcsv(all,'01_MOP_omision_por_region_fold.csv',out)
  wcsv(mop_reg,'02_MOP_resumen_por_region.csv',out)
  wcsv(checks,'03_reproduccion_etapas19_y20.csv',out)
  paths <- unique(c(occfile,file.path(d16,paste0('03_fondo_',designs,'.csv')),
                    file.path(d18,'01_conteos_particiones_intrarregionales.csv')))
  wcsv(data.frame(archivo=basename(paths),md5=unname(tools::md5sum(paths))),
       '04_fuentes_md5.csv',out)
  writeLines(c(
    'Nelima doriae | ETAPA 22 | MOP formal: disimilitud climatica multivariada',
    'DOI: https://doi.org/10.15468/dl.vvfj7v',
    'Se reproducen las etapas 19 y 20 antes de exportar.',
    'Referencia MOP: presencias + fondo de ENTRENAMIENTO de cada fold.',
    'Interes G: presencias de VALIDACION de cada fold.',
    'Paquete mop >=0.1.4: mop(type=basic, calculate_distance=TRUE,',
    'where_distance=all, scale=TRUE, center=TRUE, percentage=1).',
    'percentage=1 representa el 1% de condiciones de referencia mas proximas.',
    'Valores altos = mayor disimilitud relativa; no son probabilidades ni rangos absolutos.',
    'Las distancias solo se comparan dentro de cada diseno/fold por cambiar la referencia.',
    'La tabla agregada por region combina folds con referencias distintas: interpretacion',
    'solo descriptiva, NO para comparar distancias en escala comun.',
    'Estricto MOP = al menos una variable fuera de los limites del ambiente de entrenamiento.',
    'Distancia de etapa 21 al vecino de presencia NO equivale a distancia MOP:',
    'utilizan diferentes referencias y distintos porcentajes de vecinos.',
    'Las medianas se publican solo si hay >=3 observaciones en el subgrupo.',
    'Los folds carecen de separacion espacial de seguridad; validez exploratoria.',
    'No hay coordenadas, identificadores de GBIF ni datos individuales en el paquete.',
    'No se selecciona modelo definitivo.',
    paste('R:',R.version.string),paste('ENMeval:',as.character(v)),
    paste('mop:',as.character(utils::packageVersion('mop')))
  ),file.path(out,'LEEME.txt'))
  writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
  pkg <- 'diagnosticos_MOP_etapa22.tar.gz'
  deliver <- c('01_MOP_omision_por_region_fold.csv',
               '02_MOP_resumen_por_region.csv',
               '03_reproduccion_etapas19_y20.csv','04_fuentes_md5.csv',
               'LEEME.txt','sessionInfo.txt')
  old <- getwd()
  tryCatch({setwd(out);utils::tar(pkg,files=deliver,compression='gzip',tar='internal')},
           finally=setwd(old))
  stopifnot(file.exists(file.path(out,pkg)),
            is.finite(file.info(file.path(out,pkg))$size),
            file.info(file.path(out,pkg))$size>0)
  cat('\nETAPA 22 COMPLETADA. Diagnosticos agregados y sin coordenadas.\n')
  print(mop_reg[,c('diseno','region','evaluadas','omitidas','mediana_mop_omitidas','mediana_mop_retenidas')],row.names=FALSE)
  cat('Compartir: ',file.path(out,pkg),'\n',sep='')
})