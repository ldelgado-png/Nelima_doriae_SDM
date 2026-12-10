# Nelima doriae | ETAPA 15 | Auditoria de escenarios y candidatos de area M
# Fecha: 2026-11-07
# Fuente: GBIF DOI https://doi.org/10.15468/dl.vvfj7v
# Ejecucion: abrir Nelima_doriae_SDM.Rproj en RStudio; source(file.choose())
# Sin ajustar modelos y SIN cambiar archivos anteriores.
# Para construir M200 y M500 exploratorios, habilitar ANTES:
# options(nelima.stage15_build_masks = TRUE)
# La construccion de mascaras requiere terra y geodata (WorldClim 2.1, 5' global).

local({
  root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  if (!file.exists(file.path(root, "config.R")))
    stop("Abra primero Nelima_doriae_SDM.Rproj en RStudio.")
  result_dir <- file.path(root, "results")
  candidates <- list.dirs(result_dir, recursive = FALSE, full.names = TRUE)
  candidates <- candidates[grepl("^combined_5min_[0-9]{8}_[0-9]{6}$", basename(candidates))]
  if (!length(candidates)) stop("No existe una carpeta de resultados de la etapa 14.")
  candidates <- candidates[order(file.info(candidates)$mtime, decreasing = TRUE)]
  required <- c("01_all_records_cell_audit.csv",
                "02_one_per_cell_PRIMARY_PROVISIONAL.csv",
                "03_one_per_cell_UNCERTAINTY_MAX10KM_OR_UNKNOWN.csv",
                "04_one_per_cell_KNOWN_UNCERTAINTY_MAX10KM.csv",
                "05_one_per_cell_PRIMARY_CLIMATE_COMPLETE.csv",
                "08_counts_by_country_and_cells.csv",
                "09_counts_and_quality_checks.csv")
  sources_ok <- vapply(candidates, function(d)
    all(file.exists(file.path(d, required))), logical(1))
  if (!any(sources_ok)) stop("No se encuentra una etapa 14 completa con WorldClim validado.")
  src <- candidates[which(sources_ok)[1]]
  cat("Etapa 14 utilizada:", src, "\n")

  read_csv <- function(name) utils::read.csv(file.path(src, name),
    check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA"),
    fileEncoding = "UTF-8")
  all_records <- read_csv(required[1])
  prim <- read_csv(required[5])
  sc10 <- read_csv(required[3])
  scknown <- read_csv(required[4])
  check <- read_csv(required[7])
  must <- c("gbifID", "continent", "countryCode", "cell5_global_id",
            "longitude", "latitude", "bio1", "bio4", "bio12", "bio15",
            "climate_complete", "uncertainty_over_10km", "uncertainty_missing")
  if (!all(must %in% names(prim)) || !all(must %in% names(all_records)))
    stop("Archivos de la etapa 14 incompletos: revise las columnas obligatorias.")
  if (nrow(prim) != 505L || anyDuplicated(prim$cell5_global_id) ||
      anyDuplicated(prim$gbifID) || !all(prim$climate_complete %in% TRUE) ||
      any(!stats::complete.cases(prim[, c("bio1", "bio4", "bio12", "bio15")])))
    stop("Las 505 celdas climaticas de la etapa 14 no coinciden con las tablas compartidas.")
  if (sum(prim$continent == "EUROPE") != 469L ||
      sum(prim$countryCode == "AR") != 25L ||
      sum(prim$countryCode == "CO") != 11L)
    stop("Las presencias por region han cambiado; NO continuar automaticamente.")
  if (!all(c("check", "n") %in% names(check)) ||
      check$n[match("climate_complete_primary_cells", check$check)] != 505L)
    stop("Falla el contraste con 09_counts_and_quality_checks.csv.")

  region <- function(x) {
    ifelse(x$continent == "EUROPE", "Europa",
      ifelse(x$countryCode == "AR", "Argentina",
        ifelse(x$countryCode == "CO", "Colombia", "OTRO")))
  }
  prim$region <- region(prim)
  all_records$region <- region(all_records)
  if (any(prim$region == "OTRO")) stop("Existe una region inesperada entre las presencias.")
  scenario <- list(
    principal_todo = prim,
    sin_mayor_10km = sc10[!is.na(sc10$climate_complete) &
                              sc10$climate_complete, , drop = FALSE],
    solo_incertidumbre_conocida_max_10km = scknown[
      !is.na(scknown$climate_complete) & scknown$climate_complete, , drop = FALSE]
  )
  out <- file.path(result_dir, paste0("regional_design_", format(Sys.time(), "%Y%m%d_%H%M%S")))
  dir.create(out, recursive = TRUE)
  write_csv <- function(x, name) utils::write.csv(x, file.path(out, name),
    row.names = FALSE, fileEncoding = "UTF-8", na = "")
  regnames <- c("Europa", "Argentina", "Colombia")
  scenarios <- do.call(rbind, lapply(names(scenario), function(sn) {
    z <- scenario[[sn]]
    z$region <- region(z)
    if (anyDuplicated(z$cell5_global_id)) stop("Celdas repetidas en el escenario: ", sn)
    do.call(rbind, lapply(regnames, function(reg) {
      zz <- z[z$region == reg, , drop = FALSE]
      data.frame(escenario = sn, region = reg, celdas = nrow(zz),
        incertidumbre_ausente = sum(zz$uncertainty_missing, na.rm = TRUE),
        incertidumbre_mayor_10km = sum(zz$uncertainty_over_10km, na.rm = TRUE),
        redondeo_GBIF = if ("GBIF_coordinate_rounded" %in% names(zz))
          sum(zz$GBIF_coordinate_rounded, na.rm = TRUE) else NA_integer_,
        huella_GBIF = if ("GBIF_footprint_mismatch" %in% names(zz))
          sum(zz$GBIF_footprint_mismatch, na.rm = TRUE) else NA_integer_)
    }))
  }))
  write_csv(scenarios, "01_escenarios_climaticamente_completos_por_region.csv")

  q <- do.call(rbind, lapply(regnames, function(reg) {
    z <- all_records[all_records$region == reg, , drop = FALSE]
    data.frame(region = reg, registros_originales = nrow(z),
      sin_incertidumbre = sum(z$uncertainty_missing, na.rm = TRUE),
      incertidumbre_mayor_10km = sum(z$uncertainty_over_10km, na.rm = TRUE),
      coordenadas_redondeadas_GBIF = sum(z$GBIF_coordinate_rounded, na.rm = TRUE),
      footprint_mismatch_GBIF = sum(z$GBIF_footprint_mismatch, na.rm = TRUE))
  }))
  write_csv(q, "02_calidad_original_por_region.csv")

  # Auditar identificadores europeos entre instantanea anterior y descarga nueva,
  # sin asumir que 1171 registros significa las mismas 1171 observaciones.
  oldpath <- file.path(root, "data", "raw", "gbif_europe_snapshot.csv")
  if (file.exists(oldpath)) {
    old <- utils::read.csv(oldpath, colClasses = "character", check.names = FALSE,
                           stringsAsFactors = FALSE, fileEncoding = "UTF-8")
    if ("gbifID" %in% names(old)) {
      ids_old <- unique(stats::na.omit(old$gbifID))
      ids_new <- unique(as.character(all_records$gbifID[all_records$continent == "EUROPE"]))
      comparison <- data.frame(descarga_europea_anterior = length(ids_old),
        nueva_descarga_europea = length(ids_new),
        gbifID_compartidos = length(intersect(ids_old, ids_new)),
        solo_nueva = length(setdiff(ids_new, ids_old)),
        solo_anterior = length(setdiff(ids_old, ids_new)))
      write_csv(comparison, "03_comparacion_identificadores_europeos.csv")
    }
  }

  # Revision por gbifID sin exportar coordenadas en la tabla de auditoria.
  sa <- all_records[all_records$region %in% c("Argentina", "Colombia"), , drop = FALSE]
  cols <- intersect(c("gbifID", "countryCode", "basisOfRecord", "datasetKey",
    "coordinateUncertaintyInMeters", "quality_flags", "cell5_global_id",
    "climate_complete", "selected_primary", "selected_max10km_plus_unknown",
    "selected_known_max10km", "manual_review"), names(sa))
  write_csv(sa[, cols, drop = FALSE], "04_revision_sudamerica_sin_coordenadas.csv")
  write_csv(data.frame(archivo = file.path(src, required),
    md5 = unname(tools::md5sum(file.path(src, required)))), "05_fuentes_md5.csv")

  if (isTRUE(getOption("nelima.stage15_build_masks", FALSE))) {
    if (!requireNamespace("terra", quietly = TRUE) ||
        !requireNamespace("geodata", quietly = TRUE))
      stop("Para mascaras exploratorias instale terra y geodata.")
    wcdir <- file.path(root, "data", "raw", "worldclim_2.1_5min_global")
    if (!dir.exists(wcdir)) stop("Falta la cache de WorldClim 2.1 5' de la etapa 14.")
    wc <- geodata::worldclim_global(var = "bio", res = 5, path = wcdir)
    if (terra::nlyr(wc) != 19L ||
        any(abs(terra::res(wc) - 1/12) > 1e-6))
      stop("WorldClim no tiene las 19 capas a 5'.")
    env <- wc[[c(1, 4, 12, 15)]]
    names(env) <- c("bio1", "bio4", "bio12", "bio15")
    dir.create(file.path(out, "M_EXPLORATORIOS"), recursive = TRUE)
    areas <- list()
    for (reg in regnames) {
      zz <- prim[prim$region == reg, , drop = FALSE]
      v <- terra::vect(zz, geom = c("longitude", "latitude"), crs = "EPSG:4326")
      for (dist_km in c(200L, 500L)) {
        cat("Construyendo propuesta M:", reg, dist_km, "km\n")
        buffers <- terra::buffer(v, width = dist_km * 1000)
        poly <- terra::aggregate(buffers)
        cropped <- terra::crop(env, poly, snap = "out")
        valid <- !is.na(cropped[[1]]) & !is.na(cropped[[2]]) &
                 !is.na(cropped[[3]]) & !is.na(cropped[[4]])
        land <- terra::ifel(valid, 1, NA)
        m <- terra::mask(land, poly, touches = TRUE)
        xy <- as.matrix(zz[, c("longitude", "latitude")])
        extracted <- terra::extract(m, xy)
        if (anyNA(extracted[[1]]))
          stop("Una presencia quedo fuera de la mascara ", reg, " ", dist_km)
        f <- file.path(out, "M_EXPLORATORIOS",
          paste0("M_exploratorio_", reg, "_", dist_km, "km.tif"))
        terra::writeRaster(m, f, overwrite = FALSE,
          wopt = list(gdal = "COMPRESS=LZW"))
        cell_count <- as.numeric(terra::global(m, "sum", na.rm = TRUE)[1, 1])
        area_km2 <- as.numeric(terra::global(
          terra::cellSize(m, unit = "km", mask = TRUE), "sum", na.rm = TRUE)[1, 1])
        areas[[length(areas) + 1]] <- data.frame(region = reg,
          distancia_buffer_km = dist_km, celdas_M_clima_completo = cell_count,
          area_terrestre_km2_aprox = area_km2, registros_presencia = nrow(zz),
          archivo = basename(f))
      }
    }
    write_csv(do.call(rbind, areas), "06_alternativas_M_200_500km.csv")
  }

  notes <- c(
    "NELIMA DORIAE | Etapa 15: diagnostico multirregional, NO calibracion",
    "GBIF descarga oficial: https://doi.org/10.15468/dl.vvfj7v",
    paste("Fuente local de etapa 14:", src),
    "505 celdas climaticamente completas: 469 Europa, 25 Argentina, 11 Colombia.",
    "Los escenarios con incertidumbre < = 10 km se recalculan tras comprobar clima.",
    "Se conserva el historico europeo. No se modifican modelos, backgrounds ni data/processed.",
    "Los buffers 200/500 km son CANDIDATOS EXPLORATORIOS, no M definitivo.",
    "M requiere justificacion biogeografica y accesibilidad, no solo un buffer geometrico.",
    "Evaluar fondo por region: tres fondos independientes antes de una mezcla explicita.",
    "Las 36 celdas sudamericanas usadas para ajustar no son validacion independiente.",
    "La contribucion europea es muy dominante; evaluar sensibilidad a pesos/esfuerzo regional.",
    "Usar CV espacial y, como sensibilidad, exclusiones entre regiones; no particiones aleatorias.",
    "818 registros redondeados GBIF y 149 footprint mismatch requieren auditoria, no descarte automatico.",
    paste("Session:", R.version.string)
  )
  writeLines(notes, file.path(out, "LEEME_criterios.txt"))
  writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
  cat("\nETAPA 15 - ESCENARIOS VALIDOS POR REGION\n")
  print(scenarios, row.names = FALSE)
  cat("\nSalida:", normalizePath(out, winslash = "/"), "\n")
  cat("NO se ha ajustado un modelo ni se ha elegido M definitivo.\n")
})