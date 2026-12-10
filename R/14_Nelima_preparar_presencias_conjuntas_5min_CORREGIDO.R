# Nelima doriae | ETAPA 14 CORREGIDA | Europa + Sudamerica: presencias por celda de 5 minutos
# Correccion 07 nov 2026: terra::extract() con matriz XY no acepta ID = FALSE.
# Fuente GBIF: https://doi.org/10.15468/dl.vvfj7v
# Requiere el ZIP de la etapa 13 en data/raw/0005535-261104105008071.zip
# Abrir Nelima_doriae_SDM.Rproj y ejecutar: source(file.choose())
# NO ajusta modelos, NO modifica data/processed ni resultados historicos.
# Salidas nuevas y versionadas en results/combined_5min_YYYYMMDD_HHMMSS/
# OPCIONAL: antes de ejecutar, proporcionar raster climatico global WorldClim 2.1 5':
# options(nelima.worldclim_5m = "C:/ruta/wc2.1_5m_bio.tif")
# O autorizar expresamente la descarga de WorldClim 2.1 (~170 MB, segun servidor):
# options(nelima.download_worldclim_5m = TRUE)

local({
  root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  if (!file.exists(file.path(root, "config.R"))) {
    stop("Primero abra Nelima_doriae_SDM.Rproj en RStudio.")
  }
  if (!requireNamespace("terra", quietly = TRUE)) {
    stop("Instale terra: install.packages('terra')")
  }
  key <- "0005535-261104105008071"
  doi <- "https://doi.org/10.15468/dl.vvfj7v"
  zipfile <- file.path(root, "data", "raw", paste0(key, ".zip"))
  if (!file.exists(zipfile) || file.info(zipfile)$size < 1000) {
    stop("No encuentro el ZIP formal. Ejecute primero la etapa 13: ", zipfile)
  }
  contents <- utils::unzip(zipfile, list = TRUE)$Name
  member <- contents[basename(contents) == "occurrence.txt"]
  if (length(member) != 1L) stop("Falta occurrence.txt unico en el ZIP de GBIF.")
  con <- unz(zipfile, member, open = "r")
  occ <- tryCatch(
    utils::read.delim(con, sep = "\t", quote = "", colClasses = "character",
                      stringsAsFactors = FALSE, na.strings = c("", "NA"),
                      check.names = FALSE, fileEncoding = "UTF-8"),
    finally = close(con)
  )
  cols <- c("gbifID", "species", "acceptedScientificName", "continent", "countryCode",
            "occurrenceStatus", "decimalLongitude", "decimalLatitude",
            "coordinateUncertaintyInMeters", "basisOfRecord")
  absent <- setdiff(cols, names(occ))
  if (length(absent)) stop("El DWCA no contiene: ", paste(absent, collapse = ", "))
  if (nrow(occ) != 1261L || anyNA(occ$gbifID) || anyDuplicated(occ$gbifID)) {
    stop("La descarga difiere de la fuente verificada de 1261 registros y GBIF ID unicos.")
  }
  cont <- toupper(trimws(occ$continent))
  cont[cont %in% c("SOUTH AMERICA", "SUDAMERICA")] <- "SOUTH_AMERICA"
  if (anyNA(cont) || any(!cont %in% c("EUROPE", "SOUTH_AMERICA")) ||
      sum(cont == "EUROPE") != 1171L || sum(cont == "SOUTH_AMERICA") != 90L) {
    stop("Los continentes no coinciden con la auditoria formal (1171/90).")
  }
  xy <- data.frame(
    longitude = suppressWarnings(as.numeric(occ$decimalLongitude)),
    latitude = suppressWarnings(as.numeric(occ$decimalLatitude))
  )
  unc <- suppressWarnings(as.numeric(occ$coordinateUncertaintyInMeters))
  valid_xy <- is.finite(xy$longitude) & is.finite(xy$latitude) &
    abs(xy$longitude) <= 180 & abs(xy$latitude) <= 90 &
    !(xy$longitude == 0 & xy$latitude == 0)
  accepted <- !is.na(occ$species) & occ$species == "Nelima doriae" &
    !is.na(occ$acceptedScientificName) &
    grepl("^Nelima doriae([[:space:]]|$)", occ$acceptedScientificName)
  present <- !is.na(occ$occurrenceStatus) & toupper(occ$occurrenceStatus) == "PRESENT"
  has_coord <- if ("hasCoordinate" %in% names(occ))
    tolower(occ$hasCoordinate) %in% c("true", "t", "1") else rep(TRUE, nrow(occ))
  # El campo real de GBIF se llama hasGeospatialIssues (plural).
  no_gbif_geo_issue <- if ("hasGeospatialIssues" %in% names(occ))
    tolower(occ$hasGeospatialIssues) %in% c("false", "f", "0") else rep(TRUE, nrow(occ))

  manual_status <- rep("unreviewed", nrow(occ))
  manual_reason <- rep("", nrow(occ))
  manual_path <- file.path(root, "data", "manual_review.csv")
  if (file.exists(manual_path)) {
    mr <- utils::read.csv(manual_path, colClasses = "character",
                          stringsAsFactors = FALSE, check.names = FALSE,
                          fileEncoding = "UTF-8")
    if (!all(c("gbifID", "decision", "reason") %in% names(mr)) ||
        anyNA(mr$gbifID) || anyDuplicated(mr$gbifID)) {
      stop("El archivo manual_review.csv esta incompleto o contiene IDs repetidos.")
    }
    mr$decision <- tolower(trimws(mr$decision))
    if (any(!mr$decision %in% c("keep", "exclude", "review"))) {
      stop("Decisiones manuales admitidas: keep, exclude, review.")
    }
    m <- match(occ$gbifID, mr$gbifID)
    manual_status[!is.na(m)] <- mr$decision[m[!is.na(m)]]
    manual_reason[!is.na(m)] <- ifelse(is.na(mr$reason[m[!is.na(m)]]), "",
                                      mr$reason[m[!is.na(m)]])
  }
  fatal <- !valid_xy | !accepted | !present | !has_coord | !no_gbif_geo_issue
  excluded <- fatal | manual_status == "exclude"
  high_unc <- is.finite(unc) & unc > 10000
  missing_unc <- is.na(unc)
  # Una alerta GBIF en 'issue' no es necesariamente un error geografico.
  issue <- if ("issue" %in% names(occ)) ifelse(is.na(occ$issue), "", occ$issue) else
    rep("", nrow(occ))
  rounded <- grepl("(^|;)COORDINATE_ROUNDED(;|$)", issue)
  footprint <- grepl("(^|;)FOOTPRINT_WKT_MISMATCH(;|$)", issue)

  # Rejilla WGS84, 5' (1/12 de grado): la misma malla de WorldClim 2.1 5'.
  # El ID es de la REJILLA GLOBAL, no un identificador de una mascara regional.
  grid <- terra::rast(nrows = 2160, ncols = 4320, xmin = -180, xmax = 180,
                       ymin = -90, ymax = 90, crs = "EPSG:4326")
  global_cell <- rep(NA_integer_, nrow(occ))
  global_cell[valid_xy] <- terra::cellFromXY(grid,
    as.matrix(xy[valid_xy, c("longitude", "latitude"), drop = FALSE]))

  flag <- rep("", nrow(occ))
  add_flag <- function(mask, name) {
    i <- which(!is.na(mask) & mask)
    if (length(i)) flag[i] <<- ifelse(nzchar(flag[i]), paste(flag[i], name, sep = ";"), name)
  }
  # Exclusion automatica SOLO por invalidacion critica o exclusion manual documentada.
  add_flag(!valid_xy, "invalid_coordinates")
  add_flag(!accepted, "taxon_not_accepted_as_Nelima_doriae")
  add_flag(!present, "not_present")
  add_flag(!has_coord, "GBIF_hasCoordinate_false")
  add_flag(!no_gbif_geo_issue, "GBIF_hasGeospatialIssues_true")
  add_flag(manual_status == "exclude", "excluded_in_manual_review")
  add_flag(high_unc, "uncertainty_over_10km_REVIEW")
  add_flag(missing_unc, "uncertainty_missing_REVIEW")
  add_flag(rounded, "GBIF_coordinate_rounded_DIAGNOSTIC")
  add_flag(footprint, "GBIF_footprint_mismatch_DIAGNOSTIC")

  records <- data.frame(
    gbifID = occ$gbifID, datasetKey = if ("datasetKey" %in% names(occ))
      occ$datasetKey else NA_character_,
    continent = cont, countryCode = occ$countryCode,
    species = occ$species, acceptedScientificName = occ$acceptedScientificName,
    scientificName = if ("scientificName" %in% names(occ)) occ$scientificName else NA_character_,
    basisOfRecord = occ$basisOfRecord,
    longitude = xy$longitude, latitude = xy$latitude,
    coordinateUncertaintyInMeters = unc,
    cell5_global_id = global_cell,
    manual_review = manual_status, manual_reason = manual_reason,
    exclude_critical_or_manual = excluded,
    uncertainty_over_10km = high_unc,
    uncertainty_missing = missing_unc,
    GBIF_coordinate_rounded = rounded,
    GBIF_footprint_mismatch = footprint,
    quality_flags = flag,
    stringsAsFactors = FALSE
  )
  if (!any(!excluded)) stop("Todas las presencias fueron excluidas por reglas criticas.")

  # Seleccion reproducible: primero decisiones de revision 'keep'; despues
  # incertidumbre conocida <=10 km; luego no reportada; y al final >10 km.
  # Un unico registro por celda se usa como REPRESENTANTE; los demas se preservan.
  reps <- function(x) {
    if (!nrow(x)) return(x)
    tier <- ifelse(!is.na(x$coordinateUncertaintyInMeters) &
                     x$coordinateUncertaintyInMeters <= 10000, 1L,
                   ifelse(is.na(x$coordinateUncertaintyInMeters), 2L, 3L))
    ranked <- order(x$cell5_global_id,
                    x$manual_review != "keep", tier,
                    ifelse(is.na(x$coordinateUncertaintyInMeters), Inf,
                           x$coordinateUncertaintyInMeters),
                    x$basisOfRecord != "PRESERVED_SPECIMEN", x$gbifID)
    x <- x[ranked, , drop = FALSE]
    x[!duplicated(x$cell5_global_id), , drop = FALSE]
  }
  eligible <- records[!records$exclude_critical_or_manual, , drop = FALSE]
  if (anyNA(eligible$cell5_global_id)) stop("Presencia elegible sin celda de 5'.")
  primary <- reps(eligible)
  sens10 <- reps(eligible[!eligible$uncertainty_over_10km, , drop = FALSE])
  sens10known <- reps(eligible[!eligible$uncertainty_over_10km &
                              !eligible$uncertainty_missing, , drop = FALSE])
  records$selected_primary <- records$gbifID %in% primary$gbifID
  records$selected_max10km_plus_unknown <- records$gbifID %in% sens10$gbifID
  records$selected_known_max10km <- records$gbifID %in% sens10known$gbifID
  records$eligible <- !records$exclude_critical_or_manual
  records$within_cell_status <- ifelse(!records$eligible, "excluded_critical_or_manual",
                                      ifelse(records$selected_primary,
                                             "primary_cell_representative",
                                             "same_cell_secondary_record"))
  # Establecer referencia al gbifID representante en cada registro de la celda.
  records$representative_gbifID <- NA_character_
  ii <- match(records$cell5_global_id, primary$cell5_global_id)
  records$representative_gbifID[!is.na(ii)] <- primary$gbifID[ii[!is.na(ii)]]

  # OPCIONAL: validar los predictores contra el verdadero WorldClim 2.1 5'.
  preds <- c("bio1", "bio4", "bio12", "bio15")
  clim <- NULL
  clsrc <- getOption("nelima.worldclim_5m", NULL)
  if (!is.null(clsrc)) {
    if (inherits(clsrc, "SpatRaster")) {
      clim <- clsrc
    } else if (is.character(clsrc) && length(clsrc) == 1L && file.exists(clsrc)) {
      clim <- terra::rast(clsrc)
    } else {
      stop("nelima.worldclim_5m debe ser un archivo raster valido o SpatRaster.")
    }
  } else if (isTRUE(getOption("nelima.download_worldclim_5m", FALSE))) {
    if (!requireNamespace("geodata", quietly = TRUE)) {
      stop("Para descargar WorldClim: install.packages('geodata')")
    }
    wcdir <- file.path(root, "data", "raw", "worldclim_2.1_5min_global")
    dir.create(wcdir, recursive = TRUE, showWarnings = FALSE)
    message("Descargando/cargando WorldClim 2.1 a 5 minutos (global).")
    clim <- geodata::worldclim_global(var = "bio", res = 5, path = wcdir)
  }
  if (!is.null(clim)) {
    if (!terra::is.lonlat(clim) ||
        any(abs(terra::res(clim) - rep(1/12, 2)) > 1e-6)) {
      stop("El raster suministrado no es lon/lat a 5 minutos.")
    }
    # Una subregion es valida solo si cubre todas las ocurrencias de ambas regiones.
    # Asimismo, la cuadrícula debe estar alineada con la malla global WorldClim.
    offset_x <- (terra::xmin(clim) + 180) * 12
    offset_y <- (90 - terra::ymax(clim)) * 12
    if (abs(offset_x - round(offset_x)) > 1e-5 ||
        abs(offset_y - round(offset_y)) > 1e-5) {
      stop("El raster de 5' no esta alineado con la cuadrícula global de WorldClim.")
    }
    nm <- tolower(names(clim))
    parsed <- suppressWarnings(as.integer(sub(
      ".*bio[_\\.]?0?([0-9]{1,2})$", "\\1", nm, perl = TRUE)))
    if (all(c(1L, 4L, 12L, 15L) %in% parsed)) {
      clim <- clim[[match(c(1L, 4L, 12L, 15L), parsed)]]
    } else if (terra::nlyr(clim) == 19L) {
      clim <- clim[[c(1, 4, 12, 15)]]
    } else if (!identical(names(clim), preds)) {
      stop("No logro identificar BIO1, BIO4, BIO12 y BIO15 en el raster.")
    }
    names(clim) <- preds
    ext_cell <- terra::cellFromXY(clim[[1]], as.matrix(xy[valid_xy, , drop = FALSE]))
    if (anyNA(ext_cell)) {
      stop("El WorldClim proporcionado no cubre TODOS los registros de Europa y Sudamerica. ",
           "Use el raster global 5'; los mascaras europeos M200/M500 no sirven.")
    }
    extracted <- terra::extract(clim, as.matrix(xy))
    if (nrow(extracted) != nrow(records)) stop("Extraccion climatica incompleta.")
    validclim <- stats::complete.cases(extracted[, preds, drop = FALSE])
    validclim[!valid_xy] <- FALSE
    records$climate_complete <- validclim
    for (p in preds) records[[p]] <- suppressWarnings(as.numeric(extracted[[p]]))
    primary <- records[records$selected_primary, , drop = FALSE]
    sens10 <- records[records$selected_max10km_plus_unknown, , drop = FALSE]
    sens10known <- records[records$selected_known_max10km, , drop = FALSE]
    climate_note <- "CLIMA_VALIDADO: WorldClim 2.1 global 5', cuatro variables completas por presencia."
  } else {
    records$climate_complete <- NA
    primary <- records[records$selected_primary, , drop = FALSE]
    sens10 <- records[records$selected_max10km_plus_unknown, , drop = FALSE]
    sens10known <- records[records$selected_known_max10km, , drop = FALSE]
    climate_note <- paste(
      "SIN_VALIDACION_CLIMATICA: las 507 celdas se obtuvieron solo por coordenadas;",
      "NO usar como presencias finales hasta verificar BIO1/BIO4/BIO12/BIO15.")
  }

  # Archivos de salida nuevos; nunca se sobrescriben resultados europeos anteriores.
  stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
  out <- file.path(root, "results", paste0("combined_5min_", stamp))
  if (dir.exists(out)) stop("Ya existe la carpeta de resultados: ", out)
  dir.create(out, recursive = TRUE)
  save_csv <- function(x, fname) {
    utils::write.csv(x, file.path(out, fname), row.names = FALSE,
                     na = "", fileEncoding = "UTF-8")
  }
  save_csv(records, "01_all_records_cell_audit.csv")
  save_csv(primary, "02_one_per_cell_PRIMARY_PROVISIONAL.csv")
  save_csv(sens10, "03_one_per_cell_UNCERTAINTY_MAX10KM_OR_UNKNOWN.csv")
  save_csv(sens10known, "04_one_per_cell_KNOWN_UNCERTAINTY_MAX10KM.csv")
  if (!is.null(clim)) {
    save_csv(primary[primary$climate_complete, , drop = FALSE],
             "05_one_per_cell_PRIMARY_CLIMATE_COMPLETE.csv")
  }
  save_csv(records[records$exclude_critical_or_manual | records$uncertainty_over_10km |
                   records$uncertainty_missing | records$GBIF_footprint_mismatch,
                   , drop = FALSE], "06_critical_and_uncertainty_review.csv")
  count_cell <- aggregate(gbifID ~ cell5_global_id, data = eligible, FUN = length)
  names(count_cell)[2] <- "eligible_records_in_cell"
  count_cell <- merge(count_cell,
                      primary[, c("cell5_global_id", "gbifID", "continent", "countryCode")],
                      by = "cell5_global_id", all.x = TRUE)
  names(count_cell)[names(count_cell) == "gbifID"] <- "representative_gbifID"
  save_csv(count_cell[order(-count_cell$eligible_records_in_cell), ],
           "07_cell_sampling_density.csv")
  country <- unique(records[, c("continent", "countryCode")])
  country <- country[order(country$continent, country$countryCode), , drop = FALSE]
  country$original_records <- vapply(seq_len(nrow(country)), function(i)
    sum(records$continent == country$continent[i] &
        records$countryCode == country$countryCode[i]), integer(1))
  country$eligible_records <- vapply(seq_len(nrow(country)), function(i)
    sum(eligible$continent == country$continent[i] &
        eligible$countryCode == country$countryCode[i]), integer(1))
  country$primary_cells <- vapply(seq_len(nrow(country)), function(i)
    sum(primary$continent == country$continent[i] &
        primary$countryCode == country$countryCode[i]), integer(1))
  country$sensitivity_cells_max10km_or_unknown <- vapply(seq_len(nrow(country)), function(i)
    sum(sens10$continent == country$continent[i] &
        sens10$countryCode == country$countryCode[i]), integer(1))
  if (!is.null(clim)) {
    country$primary_cells_climate_complete <- vapply(seq_len(nrow(country)), function(i)
      sum(primary$continent == country$continent[i] &
          primary$countryCode == country$countryCode[i] & primary$climate_complete), integer(1))
  }
  save_csv(country, "08_counts_by_country_and_cells.csv")
  flags <- data.frame(
    check = c("original", "Europe", "South America", "unique_gbifIDs",
              "invalid_or_taxon_or_manual", "uncertainty_over_10km", "missing_uncertainty",
              "GBIF_issue_coordinate_rounded", "GBIF_issue_footprint_mismatch",
              "eligible", "primary_5min_cells", "sensitivity_u10km_unknown_cells",
              "sensitivity_known_u10km_cells",
              "climate_complete_primary_cells"),
    n = c(nrow(records), sum(cont == "EUROPE"), sum(cont == "SOUTH_AMERICA"),
          length(unique(records$gbifID)), sum(excluded), sum(high_unc), sum(missing_unc),
          sum(rounded), sum(footprint), nrow(eligible), nrow(primary), nrow(sens10),
          nrow(sens10known),
          if (is.null(clim)) NA_integer_ else sum(primary$climate_complete)))
  save_csv(flags, "09_counts_and_quality_checks.csv")
  md5 <- unname(tools::md5sum(zipfile))
  notes <- c(
    "NELIMA DORIAE | ETAPA 14 | EUROPA + SUDAMERICA | 2026-11-07",
    paste("DOI GBIF:", doi), paste("GBIF download key:", key),
    paste("Original ZIP md5:", md5), paste("Original observations:", nrow(records)),
    paste("Eligible after critical/manual exclusions:", nrow(eligible)),
    paste("Distinct 5' geographic cells:", nrow(primary)),
    paste("Europe 5' cells:", sum(primary$continent == "EUROPE")),
    paste("South America 5' cells:", sum(primary$continent == "SOUTH_AMERICA")),
    paste("Sensitivity cells <=10km/unknown:", nrow(sens10)),
    paste("Sensitivity cells known <=10km:", nrow(sens10known)),
    climate_note,
    "The world grid is 4320 x 2160 lon/lat cells, 5 arc minutes, anchored at -180/90.",
    "Each retained cell has ONE representative GBIF occurrence; other records remain audited.",
    "Uncertainty > 10 km and missing uncertainty are reviewed, NOT silently deleted.",
    "Keep/exclude decisions are read from existing data/manual_review.csv without changing it.",
    "GBIF 'issue' contains taxonomy and coordinate flags; no automatic deletion from issue text.",
    "The 5' geographic grid is not a complete climatic check unless WorldClim raster was supplied.",
    "No background/M area has been defined for the joint model yet.",
    "Do NOT reuse Europe-only M200/M500 background masks for a joint model.",
    "South American presences used for fitting cannot later act as independent holdout records.",
    "Avoid random presence train/test splits; design spatial and continent-aware evaluation.",
    "Do not treat all original occurrences as independent observations.",
    "No previous project files have been modified by this script."
  )
  writeLines(notes, file.path(out, "LEEME_metodologia.txt"))
  writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
  cat("\nETAPA 14 COMPLETADA: EUROPA + SUDAMERICA\n")
  print(country, row.names = FALSE)
  cat("\nChequeos:\n")
  print(flags, row.names = FALSE)
  cat("\n", climate_note, "\n", sep = "")
  cat("\nResultados: ", normalizePath(out, winslash = "/"), "\n", sep = "")
  cat("Conserve esta carpeta y comparta 08_counts_by_country_and_cells.csv y ",
      "09_counts_and_quality_checks.csv antes del ajuste.\n", sep = "")
})