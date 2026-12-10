# Nelima doriae | ETAPA 20 - omision regional DENTRO de folds latitudinales.
# Fuente formal: GBIF.org (2026) https://doi.org/10.15468/dl.vvfj7v
# Diagnostico L/RM1 en cuatro disenos; NO selecciona un modelo definitivo.
# REAJUSTA solo L/RM1 mediante ENMeval y el callback user.eval para recuperar
# predicciones de validacion fold por fold. No accede a coordenadas publicas.
# NUNCA compartir carpetas PRIVADO ni resultados originales de etapas 16/18/19.
# Ejecutar en RStudio desde Nelima_doriae_SDM.Rproj: source(file.choose()).

local({
  root <- normalizePath(getwd(), winslash = '/', mustWork = TRUE)
  if (!file.exists(file.path(root, 'config.R'))) {
    stop('Abra primero Nelima_doriae_SDM.Rproj en RStudio.')
  }
  for (pkg in c('ENMeval','maxnet')) {
    if (!requireNamespace(pkg, quietly=TRUE)) stop('Instalar: ',pkg)
  }
  ver <- utils::packageVersion('ENMeval')
  if (ver < '2.0.5' || ver >= '3.0.0') stop('ENMeval fuera de la familia 2.0.5-2.x.')

  regions <- c('Europa','Argentina','Colombia')
  preds <- c('bio1','bio4','bio12','bio15')
  all_designs <- c('M200_proporcional_area','M200_igual_por_region',
                   'M500_proporcional_area','M500_igual_por_region')
  designs <- getOption('nelima.stage20_designs',all_designs)
  if (!is.character(designs) || !length(designs) ||
      anyDuplicated(designs) || !all(designs %in% all_designs)) {
    stop('Opciones invalidas en nelima.stage20_designs.')
  }
  rd <- function(p) utils::read.csv(p,check.names=FALSE,stringsAsFactors=FALSE,
                                    fileEncoding='UTF-8')
  hash <- function(p) unname(tools::md5sum(p))
  find_dirs <- function(prefix) {
    x <- list.dirs(file.path(root,'results'),recursive=FALSE,full.names=TRUE)
    x <- x[grepl(paste0('^',prefix,'_[0-9]{8}_[0-9]{6}$'),basename(x))]
    x[order(file.info(x)$mtime,decreasing=TRUE)]
  }
  d16s <- find_dirs('regional_backgrounds')
  d18s <- find_dirs('regional_spatial_folds')
  d19s <- find_dirs('spatial_latitude_enmeval')
  if (!length(d16s) || !length(d18s) || !length(d19s))
    stop('Faltan carpetas de resultados de alguna etapa 16, 18 o 19.')

  names16 <- c('01_presencias_484_clima_completo_y_folds.csv',
               paste0('03_fondo_',all_designs,'.csv'))
  paired <- FALSE
  for (d18 in d18s) {
    fm <- file.path(d18,'03_integridad_entradas_md5.csv')
    if (!file.exists(fm)) next
    m <- rd(fm)
    if (!all(c('archivo','md5') %in% names(m)) || anyDuplicated(m$archivo)) next
    for (d16 in d16s) {
      if (!all(file.exists(file.path(d16,names16)))) next
      idx <- match(names16,m$archivo)
      if (anyNA(idx)) next
      if (identical(as.character(m$md5[idx]),unname(tools::md5sum(file.path(d16,names16))))) {
        paired <- TRUE; break
      }
    }
    if (paired) break
  }
  if (!paired) stop('No hay par de etapas 16 y 18 compatible por MD5.')
  p_fo <- file.path(d18,'PRIVADO_IDS_CELDAS_NO_COMPARTIR',
                    'presencias_folds_latitude.csv')
  if (!file.exists(p_fo)) stop('Falta archivo privado de folds de presencias.')
  occfile <- file.path(d16,names16[1])
  occ <- rd(occfile)
  required <- c('cell5_global_id','region','longitude','latitude',preds)
  if (nrow(occ)!=484L || !all(required %in% names(occ)) ||
      anyDuplicated(occ$cell5_global_id) || anyNA(occ$cell5_global_id) ||
      anyNA(occ[,preds,drop=FALSE]) ||
      !identical(as.integer(table(factor(occ$region,levels=regions))),c(450L,23L,11L)))
    stop('La tabla de presencias no concuerda con la etapa 19.')
  f_occ <- rd(p_fo)
  ixo <- match(as.character(occ$cell5_global_id),as.character(f_occ$cell5_global_id))
  if (anyNA(ixo) || nrow(f_occ)!=nrow(occ) || anyDuplicated(f_occ$cell5_global_id) ||
      any(f_occ$region[ixo]!=occ$region)) stop('ID/regiones de folds de presencias inconsistentes.')
  of <- as.integer(f_occ$fold[ixo])
  if (anyNA(of) || !all(of %in% 1:3)) stop('Folds de presencias invalidos.')
  counts <- table(factor(occ$region,levels=regions),factor(of,levels=1:3))
  expected_counts <- c(150L,8L,4L,150L,7L,3L,150L,8L,4L)
  if (!identical(as.integer(counts),expected_counts)) stop('Conteos regionales distintos de etapa 18.')

  # Localizar tablas ENMeval de etapa 19 CON IDENTIDAD de entradas comprobada.
  references <- list()
  for (design in designs) {
    bgfile <- file.path(d16,paste0('03_fondo_',design,'.csv'))
    ref <- NULL
    for (d19 in d19s) {
      manifest <- file.path(d19,'04_fuentes_md5.csv')
      results <- file.path(d19,paste0('diseno_',design,'_folds.csv'))
      if (!all(file.exists(c(manifest,results)))) next
      mm <- rd(manifest)
      if (!all(c('archivo','md5') %in% names(mm))) next
      want <- c(basename(occfile),basename(bgfile))
      j <- match(want,mm$archivo)
      if (anyNA(j) || !identical(as.character(mm$md5[j]),unname(tools::md5sum(c(occfile,bgfile))))) next
      rr <- rd(results)
      rr <- rr[rr$tune.args=='fc.L_rm.1',,drop=FALSE]
      if (nrow(rr)!=3L || anyDuplicated(rr$fold) ||
          !identical(sort(as.integer(rr$fold)),1:3) || any(!is.finite(rr$or.10p))) next
      ref <- rr[match(1:3,as.integer(rr$fold)),,drop=FALSE]
      break
    }
    if (is.null(ref)) stop('No se hallaron las validaciones originales de etapa 19: ',design)
    references[[design]] <- ref
  }

  dateid <- format(Sys.time(),'%Y%m%d_%H%M%S')
  out <- file.path(root,'results',paste0('regional_fold_omission_',dateid))
  if (dir.exists(out)) stop('La carpeta de salida ya existe.')
  dir.create(out,recursive=TRUE)
  taball <- list(); checkall <- list(); failures <- list()
  write_safe <- function(x,name) utils::write.csv(x,file.path(out,name),
                                      row.names=FALSE,na='',fileEncoding='UTF-8')
  same_matrix <- function(a,b) {
    is.matrix(a) && is.matrix(b) && identical(dim(a),dim(b)) &&
      isTRUE(all.equal(unname(a),unname(b),tolerance=1e-7,check.attributes=FALSE))
  }
  set.seed(20261107)
  for (design in designs) {
    message('\nEtapa 20: ',design,' (L/RM1).')
    bgfile <- file.path(d16,paste0('03_fondo_',design,'.csv'))
    bg <- rd(bgfile)
    fbfile <- file.path(d18,'PRIVADO_IDS_CELDAS_NO_COMPARTIR',
                        paste0('fondo_',design,'_folds_latitude.csv'))
    if (!file.exists(fbfile) || nrow(bg)!=10000 || anyNA(bg[,preds,drop=FALSE]) ||
        anyDuplicated(bg$cell5_global_id)) stop('Fondo o folds incompletos: ',design)
    bf <- rd(fbfile)
    ib <- match(as.character(bg$cell5_global_id),as.character(bf$cell5_global_id))
    if (anyNA(ib) || nrow(bf)!=nrow(bg) || anyDuplicated(bf$cell5_global_id) ||
        any(bf$region[ib]!=bg$region)) stop('Fonds/IDs/folds inconsistentes: ',design)
    bfold <- as.integer(bf$fold[ib])
    if (anyNA(bfold) || !all(bfold %in% 1:3)) stop('Folds de fondo invalidos.')
    expected_occs <- lapply(1:3,function(k) as.matrix(occ[of==k,preds,drop=FALSE]))
    expected_clamped <- lapply(1:3,function(k) {
      train <- rbind(occ[of!=k,preds,drop=FALSE],bg[bfold!=k,preds,drop=FALSE])
      low <- vapply(train,min,numeric(1)); high <- vapply(train,max,numeric(1))
      x <- expected_occs[[k]]
      for (j in seq_along(preds)) x[,j] <- pmax(low[j],pmin(high[j],x[,j]))
      x
    })
    expected_clamped_occ_only <- lapply(1:3,function(k) {
      train <- occ[of!=k,preds,drop=FALSE]
      low <- vapply(train,min,numeric(1)); high <- vapply(train,max,numeric(1))
      x <- expected_occs[[k]]
      for (j in seq_along(preds)) x[,j] <- pmax(low[j],pmin(high[j],x[,j]))
      x
    })
    records <- list()
    ref <- references[[design]]
    custom <- function(vars) {
      if (!all(preds %in% names(vars$occs.val.z)))
        stop('Callback sin los cuatro predictores de validacion.')
      z <- as.matrix(vars$occs.val.z[,preds,drop=FALSE])
      compatible <- which(vapply(1:3,function(k) {
        same_matrix(z,expected_occs[[k]]) || same_matrix(z,expected_clamped[[k]]) ||
          same_matrix(z,expected_clamped_occ_only[[k]])
      },logical(1)))
      if (length(compatible)!=1L) stop('No fue posible asociar de forma UNIVOCA predicciones con fold. No se atribuiran a regiones.')
      k <- compatible[1]
      pred_val <- as.numeric(vars$occs.val.pred)
      pred_train <- as.numeric(vars$occs.train.pred)
      if (length(pred_val)!=nrow(z) || any(!is.finite(pred_val)) ||
          !length(pred_train) || any(!is.finite(pred_train)))
        stop('Predicciones ausentes o no finitas.')
      # Replicar el umbral exacto de ENMeval::calc.10p.trainThresh.
      nt <- length(pred_train)
      index90 <- if (nt < 10L) floor(nt*0.9) else ceiling(nt*0.9)
      threshold <- rev(sort(pred_train))[index90]
      target <- as.numeric(ref$or.10p[ref$fold==k])
      omit_lt <- pred_val < threshold
      omit_le <- pred_val <= threshold
      if (abs(mean(omit_lt)-target)<1e-9) {
        omitted <- omit_lt; rule <- '<'
      } else if (abs(mean(omit_le)-target)<1e-9) {
        omitted <- omit_le; rule <- '<='
      } else {
        stop('La omision calculada no reproduce ENMeval original (',design,
             ', fold ',k,'). Revisar algoritmo del umbral; no publicar desagregacion.')
      }
      which_region <- occ$region[of==k]
      if (length(which_region)!=length(omitted)) stop('Alineacion de presencia/regiones invalida.')
      byreg <- do.call(rbind,lapply(regions,function(r) {
        ix <- which(which_region==r)
        data.frame(diseno=design,modelo='fc.L_rm.1',fold=k,region=r,
          presencias_validacion=length(ix),omitidas=sum(omitted[ix]),
          omision_10p_region=mean(omitted[ix]),
          threshold_training_10p=threshold,regla_comparacion=rule)
      }))
      records[[length(records)+1L]] <<- byreg
      return(data.frame(control_regional=1))
    }
    # La ejecucion del callback es secuencial (parallel=FALSE).
    ev <- ENMeval::ENMevaluate(
      occs=occ[,c('longitude','latitude',preds),drop=FALSE],
      bg=bg[,c('longitude','latitude',preds),drop=FALSE],
      tune.args=list(fc='L',rm=1),
      partitions='user',user.grp=list(occs.grp=of,bg.grp=bfold),
      algorithm='maxnet',
      other.settings=list(validation.bg='partition',pred.type='cloglog',
                          abs.auc.diff=FALSE,addsamplestobackground=TRUE),
      doClamp=TRUE,raster.preds=FALSE,overlap=FALSE,
      user.eval=custom,parallel=FALSE,quiet=TRUE,taxon.name='Nelima doriae')
    if (length(records)!=3L) stop('El callback no fue ejecutado exactamente una vez por fold: ',design)
    dd <- do.call(rbind,records)
    if (anyDuplicated(dd[,c('diseno','fold','region')]) ||
        !identical(sort(unique(as.integer(dd$fold))),1:3) ||
        anyNA(dd$omision_10p_region)) stop('Desagregacion inesperada.')
    pp <- as.data.frame(ENMeval::eval.results.partitions(ev))
    pp <- pp[pp$tune.args=='fc.L_rm.1',,drop=FALSE]
    if (nrow(pp)!=3) stop('No hay tres folds ENMeval nuevos.')
    pp <- pp[match(1:3,as.integer(as.character(pp$fold))),,drop=FALSE]
    cc <- do.call(rbind,lapply(1:3,function(k) {
      x <- dd[dd$fold==k,,drop=FALSE]
      n <- sum(x$presencias_validacion)
      om <- sum(x$omitidas)
      data.frame(diseno=design,fold=k,n_presencias=n,n_omitidas=om,
                 omision_recalculada=om/n,
                 omision_enmeval_nueva=as.numeric(pp$or.10p[k]),
                 omision_enmeval_etapa19=as.numeric(ref$or.10p[k]),
                 coincide=abs(om/n-pp$or.10p[k])<1e-9 &&
                   abs(om/n-ref$or.10p[k])<1e-9)
    }))
    if (!all(cc$coincide) || !identical(cc$n_presencias,c(162L,160L,162L)))
      stop('La reproduccion de ENMeval fue inconsistente; no emitir desagregacion de ',design)
    taball[[design]] <- dd
    checkall[[design]] <- cc
    message('Verificado: ',design,' | omisiones ',paste(cc$n_omitidas,collapse='/'),
            ' para folds 1/2/3.')
    # La desagregacion se guardara SOLO despues de verificar TODOS los disenos.
    rm(ev)
  }
  full <- do.call(rbind,taball)
  checks <- do.call(rbind,checkall)
  rownames(full) <- NULL; rownames(checks) <- NULL
  pooled <- aggregate(cbind(presencias_validacion,omitidas)~diseno+modelo+region,
                      data=full,FUN=sum)
  pooled$omision_10p_region <- pooled$omitidas/pooled$presencias_validacion
  write_safe(full,'01_omision_por_region_y_fold_L_RM1.csv')
  write_safe(pooled,'02_omision_regional_agregada_L_RM1.csv')
  write_safe(checks,'03_control_reproduccion_ENMeval.csv')
  sources <- unique(c(occfile,file.path(d16,paste0('03_fondo_',designs,'.csv')),
                      file.path(d18,'01_conteos_particiones_intrarregionales.csv')))
  write_safe(data.frame(archivo=basename(sources),md5=unname(tools::md5sum(sources))),
             '04_fuentes_md5.csv')
  writeLines(c(
    'Nelima doriae | ETAPA 20 | Auditoria de omision por region en bandas latitudinales.',
    'DOI: https://doi.org/10.15468/dl.vvfj7v',
    'Se uso ENMeval con la MISMA estructura de folds, presencia y fondo de etapa 19.',
    'Solo configuracion L/RM1. Datos de salida AGREGADOS, sin coordenadas ni GBIF IDs.',
    'Los folds contienen las tres regiones. La omision por region es validacion exploratoria.',
    'Control obligatorio: la suma de omisiones regionales reproduce al fold de etapa 19.',
    'La omision regional agrupada no reemplaza validacion por exclusión regional de etapa 17.',
    'Bandas sin distancia tampon; no afirmar independencia espacial plena.',
    'NO se selecciono modelo definitivo, NO se produjeron mapas.',
    paste('R:',R.version.string),paste('ENMeval:',ver)
  ),file.path(out,'LEEME.txt'))
  writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
  files <- c('01_omision_por_region_y_fold_L_RM1.csv',
             '02_omision_regional_agregada_L_RM1.csv',
             '03_control_reproduccion_ENMeval.csv','04_fuentes_md5.csv',
             'LEEME.txt','sessionInfo.txt')
  oldwd <- getwd()
  tryCatch({setwd(out);utils::tar('diagnosticos_regionales_etapa20.tar.gz',
                                files=files,compression='gzip',tar='internal')},
           finally=setwd(oldwd))
  cat('\nETAPA 20 COMPLETADA, sin coordenadas en el paquete.\n',
      'Resultados: ',out,'\n',sep='')
  print(pooled,row.names=FALSE)
  cat('Compartir: ',file.path(out,'diagnosticos_regionales_etapa20.tar.gz'),'\n',sep='')
})