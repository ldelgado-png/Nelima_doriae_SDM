# Nelima doriae | ETAPA 28 — cierre documental del modelo conjunto
# Ejecutar desde Nelima_doriae_SDM.Rproj con source(file.choose()).
# LECTURA SOLAMENTE: no recalibra, no descarga, no altera rasters, ni publica coordenadas.
# GBIF DOI: https://doi.org/10.15468/dl.vvfj7v
local({
  root <- normalizePath(getwd(),winslash='/',mustWork=TRUE)
  if (!file.exists(file.path(root,'config.R'))) stop('Abra Nelima_doriae_SDM.Rproj antes de ejecutar.')
  base <- file.path(root,'results')
  if (!dir.exists(base)) stop('No existe results/.')
  regions <- c('Europa','Argentina','Colombia')
  designs <- c('M200_proporcional_area','M200_igual_por_region',
               'M500_proporcional_area','M500_igual_por_region')
  chosen_design <- 'M200_proporcional_area'
  chosen_id <- 'fc.L_rm.1'
  asnum <- function(x) suppressWarnings(as.numeric(x))
  readcsv <- function(x) utils::read.csv(x,check.names=FALSE,stringsAsFactors=FALSE,fileEncoding='UTF-8')
  find_dirs <- function(prefix) {
    x <- list.dirs(base,recursive=FALSE,full.names=TRUE)
    x <- x[grepl(paste0('^',prefix,'_[0-9]{8}_[0-9]{6}$'),basename(x))]
    x[order(file.info(x)$mtime,decreasing=TRUE)]
  }
  records <- list()
  add <- function(section,check,result,detail='') {
    records[[length(records)+1L]] <<- data.frame(seccion=section,comprobacion=check,
      resultado=result,detalle=detail,stringsAsFactors=FALSE)
  }
  # 1. Presencias y fondos: no exporta ninguna coordenada.
  d16 <- find_dirs('regional_backgrounds'); d19 <- find_dirs('spatial_latitude_enmeval')
  occ <- NULL; best16 <- NULL; summaries <- list(); parts_all <- list()
  for (d in d16) {
    f <- file.path(d,'01_presencias_484_clima_completo_y_folds.csv')
    if (!file.exists(f)) next
    tab <- readcsv(f)
    if (nrow(tab)==484 && 'region' %in% names(tab) &&
        identical(as.integer(table(factor(tab$region,levels=regions))),c(450L,23L,11L))) {
      best16 <- d; occ <- tab; break
    }
  }
  if (is.null(best16)) {
    add('Entradas','484 presencias 450/23/11','NO VERIFICADO','Falta etapa 16 compatible')
  } else {
    add('Entradas','484 presencias 450/23/11','OK','484 celdas; Europa=450, Argentina=23, Colombia=11')
    for(design in designs) {
      bg <- file.path(best16,paste0('03_fondo_',design,'.csv'))
      if(!file.exists(bg)) {add('Entradas',paste('Fondo',design),'NO VERIFICADO');next}
      z <- readcsv(bg)
      add('Entradas',paste('Fondo',design),if(nrow(z)==10000)'OK' else 'REVISAR',
          paste('Puntos de fondo=',nrow(z)))
    }
  }
  # 2. Resultados completos de etapa 19. Buscar por diseño, nunca inventar métricas.
  for(design in designs) {
    found <- FALSE
    for(d in d19) {
      f <- file.path(d,paste0('diseno_',design,'_resumen.csv'))
      ff <- file.path(d,paste0('diseno_',design,'_folds.csv'))
      if(!file.exists(f)||!file.exists(ff)) next
      x <- readcsv(f); z <- readcsv(ff)
      if(nrow(x)!=6L || nrow(z)!=18L ||
         !all(c('tune.args','auc.val.avg','or.10p.avg') %in% names(x)) ||
         anyDuplicated(x$tune.args) || !all(c('tune.args','fold','or.10p') %in% names(z))) next
      # Comprobar que las salidas de etapa 19 correspondan exactamente a etapa 16.
      if(!is.null(best16)) {
        mf <- file.path(d,'04_fuentes_md5.csv')
        if(!file.exists(mf)) next
        mm <- readcsv(mf)
        want <- c('01_presencias_484_clima_completo_y_folds.csv',
                  paste0('03_fondo_',design,'.csv'))
        if(!all(c('archivo','md5') %in% names(mm))) next
        ii <- match(want,mm$archivo)
        if(anyNA(ii) ||
           !identical(as.character(mm$md5[ii]),
                      unname(tools::md5sum(file.path(best16,want))))) next
      }
      sel <- x[x$tune.args==chosen_id,,drop=FALSE]
      k <- z[z$tune.args==chosen_id,,drop=FALSE]
      if(nrow(sel)!=1L || nrow(k)!=3L || anyDuplicated(k$fold)) next
      summaries[[design]] <- sel
      parts_all[[design]] <- k[order(as.integer(as.character(k$fold))),,drop=FALSE]
      add('Validacion espacial',design,'OK','6 candidatos / 18 evaluaciones por fold')
      found <- TRUE; break
    }
    if(!found) add('Validacion espacial',design,'NO VERIFICADO','Falta salida completa etapa 19')
  }
  if(length(summaries)==4L) {
    comp <- do.call(rbind,lapply(names(summaries),function(d) {
      a <- summaries[[d]]
      data.frame(diseno=d,modelo=chosen_id,AUC=asnum(a$auc.val.avg),
        CBI=if('cbi.val.avg' %in% names(a)) asnum(a$cbi.val.avg) else NA_real_,
        omision_media=asnum(a$or.10p.avg),stringsAsFactors=FALSE)
    }))
    rownames(comp) <- NULL
    n <- c(162L,160L,162L)
    k <- parts_all[[chosen_design]]
    counts <- asnum(k$or.10p)*n
    if(any(!is.finite(counts)) || any(abs(counts-round(counts))>1e-6)) {
      add('Validacion espacial','Omisiones folds M200','REVISAR','No equivalen a recuentos enteros')
    } else {
      counts <- as.integer(round(counts))
      correct <- identical(counts,c(39L,9L,3L)) && sum(counts)==51L
      add('Validacion espacial','Omisiones folds M200',if(correct)'OK' else 'REVISAR',
          paste('Omitidas=',paste(counts,collapse='/'),'; total=',sum(counts),'/484'))
    }
    m <- comp[comp$diseno==chosen_design,,drop=FALSE]
    add('Modelo principal','M200 proporcional L/RM1',
        if(abs(m$AUC-0.706)<0.002 && abs(m$omision_media-0.1052)<0.002)'OK' else 'REVISAR',
        sprintf('AUC %.4f / CBI %.4f / omision %.4f',m$AUC,m$CBI,m$omision_media))
  } else comp <- data.frame()
  # 3. Evaluacion de transferencia entre regiones, separada de las bandas latitudinales.
  checked_regional <- FALSE
  for(d in find_dirs('joint_enmeval')) {
    f <- file.path(d,paste0('por_diseno_',chosen_design,'_folds.csv'))
    if(!file.exists(f)) next
    z <- readcsv(f)
    if(!all(c('tune.args','fold','or.10p') %in% names(z))) next
    z <- z[z$tune.args==chosen_id,,drop=FALSE]
    if(nrow(z)!=3L) next
    z <- z[order(as.integer(as.character(z$fold))),,drop=FALSE]
    omitted <- asnum(z$or.10p)*c(450,23,11)
    if(any(!is.finite(omitted))) next
    add('Transferencia regional','Leave-one-region-out',
      if(all(abs(omitted-c(18,5,0))<1e-6))'OK' else 'REVISAR',
      paste('Omitidas Europa/Argentina/Colombia=',paste(round(omitted,2),collapse='/')))
    checked_regional <- TRUE; break
  }
  if(!checked_regional) add('Transferencia regional','Leave-one-region-out','NO VERIFICADO',
     'Falta salida etapa 17; NO sustituirla por bandas latitudinales')
  # 4. Auditoria de la desagregacion regional en los folds multirregionales.
  checked_regfold <- FALSE
  for(d in find_dirs('regional_fold_omission')) {
    f <- file.path(d,'02_omision_regional_agregada_L_RM1.csv')
    if(!file.exists(f)) next
    x <- readcsv(f)
    if(!all(c('diseno','region','omitidas','presencias_validacion') %in% names(x))) next
    x <- x[x$diseno==chosen_design,,drop=FALSE]
    if(nrow(x)!=3L || anyDuplicated(x$region)) next
    x <- x[match(regions,x$region),,drop=FALSE]
    v <- as.integer(x$omitidas)
    add('Region dentro de fold','Omisiones 45/6/0',
      if(identical(v,c(45L,6L,0L)) && sum(v)==51L)'OK' else 'REVISAR',
      paste('Europa/Argentina/Colombia=',paste(v,collapse='/')))
    checked_regfold <- TRUE;break
  }
  if(!checked_regfold) add('Region dentro de fold','Omisiones 45/6/0','NO VERIFICADO',
    'Solo consta en manuscrito: se necesita salida de etapa 20')
  # 5. Resultados finales de transferencia (etapa 25), sin reentrenar.
  checked_mess <- FALSE
  for(d in find_dirs('neotropico_MESS_M200_L_RM1')) {
    f <- file.path(d,'MESS_continuo_Neotropico_M200_proporcional_L_RM1.tif')
    s <- file.path(d,'IDONEIDAD_Neotropico_M200_proporcional_L_RM1.tif')
    if(!all(file.exists(c(f,s)))) next
    if(!requireNamespace('terra',quietly=TRUE)) {
      add('Proyeccion','MESS real','NO VERIFICADO','Instalar terra');break
    }
    x <- terra::rast(f); y <- terra::rast(s)
    if(!isTRUE(terra::compareGeom(x,y,stopOnError=FALSE))) {
      add('Proyeccion','MESS real','REVISAR','Geometrias distintas');break
    }
    valid <- as.numeric(terra::global(!is.na(x)&!is.na(y),'sum',na.rm=TRUE)[1,1])
    novel <- as.numeric(terra::global(terra::ifel(x<0,1,0),'sum',na.rm=TRUE)[1,1])
    ok <- valid==279947 && novel==12923
    add('Proyeccion','MESS real',if(ok)'OK' else 'REVISAR',
      paste('Celdas=',valid,'; MESS negativo=',novel,
            '; porcentaje=',sprintf('%.3f',100*novel/valid)))
    checked_mess <- TRUE;break
  }
  if(!checked_mess) add('Proyeccion','MESS real','NO VERIFICADO',
     'Faltan GeoTIFF de etapa 25; porcentajes del manuscrito no comprobados localmente')
  # 6. Archivo cartografico final: verifica presencia, no equivalencia visual.
  found_fig <- FALSE
  for(d in find_dirs('neotropico_MESS_figura_con_puntos')) {
    f <- file.path(d,'FIGURA_Nelima_NEOTROPICO_MESS_CON_REGISTROS_300dpi.png')
    if(file.exists(f) && file.info(f)$size>0) {
      add('Figura','Figura con registros','OK',
          paste('PNG disponible; MD5',unname(tools::md5sum(f))))
      found_fig <- TRUE;break
    }
  }
  if(!found_fig) add('Figura','Figura con registros','NO VERIFICADO',
      'Falta carpeta local etapa 27, no alterar la figura del manuscrito sin verificar')
  # 7. Entregable seguro y sin identificadores de ocurrencias.
  out <- file.path(base,paste0('cierre_documental_modelo_',format(Sys.time(),'%Y%m%d_%H%M%S')))
  if(dir.exists(out)) stop('Salida ya existe.')
  dir.create(out,recursive=TRUE)
  tab <- do.call(rbind,records)
  utils::write.csv(tab,file.path(out,'01_control_cierre.csv'),row.names=FALSE,fileEncoding='UTF-8')
  if(nrow(comp)) utils::write.csv(comp,file.path(out,'02_comparacion_L_RM1.csv'),row.names=FALSE)
  notes <- c('NELIMA DORIAE — CIERRE DOCUMENTAL (NO AJUSTA MODELOS)',
    'DOI del conjunto conjunto Europa-Argentina-Colombia: 10.15468/dl.vvfj7v',
    'Modelo candidato principal: M200_proporcional_area, fc.L_rm.1',
    'Diferenciar: validacion leave-one-region-out (etapa 17) y bandas latitudinales (etapa 19).',
    'Las bandas latitudinales no tienen buffer espacial de exclusion.',
    'La validacion colombiana no es independiente de la seleccion/entrenamiento con registros colombianos.',
    'Los valores cloglog no son probabilidades de presencia o invasion.',
    'Las proporciones de MESS se calculan en celdas de raster, no superficie ajustada por latitud.',
    'No difundir coordenadas, archivos privados, modelos RDS ni fondos sin revisar.',
    'REVISAR y NO VERIFICADO requieren comprobacion antes de cerrar el manuscrito.',
    paste('R:',R.version.string))
  writeLines(notes,file.path(out,'LEEME.txt'),useBytes=TRUE)
  writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
  files <- list.files(out,full.names=FALSE)
  z <- file.path(out,'diagnosticos_cierre_para_compartir.tar.gz')
  old <- getwd();tryCatch({setwd(out);utils::tar(z,files=files,compression='gzip',tar='internal')},finally=setwd(old))
  cat('\nCIERRE DOCUMENTAL COMPLETADO (sin reajuste de modelos)\n')
  print(tab,row.names=FALSE)
  cat('\nArchivo para compartir: ',z,'\n',sep='')
})