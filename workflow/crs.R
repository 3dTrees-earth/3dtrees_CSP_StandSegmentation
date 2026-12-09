# Coordinate reference rules: reading the point cloud CRS, local frames and
# stand-ins, horizontal comparison with a DTM, and WGS84 positions.

point_cloud_crs <- function(header) {
  parse_wkt <- function(records) {
    wkt <- records[["WKT OGC CS"]][["WKT OGC COORDINATE SYSTEM"]]
    if (!is.character(wkt) || length(wkt) != 1L || !nzchar(wkt)) return(NULL)
    tryCatch(suppressWarnings(sf::st_crs(wkt)), error = function(error) NULL)
  }
  candidates <- list(
    tryCatch(suppressWarnings(sf::st_crs(header)), error = function(error) NULL),
    parse_wkt(header@EVLR),
    parse_wkt(header@VLR)
  )
  valid <- Filter(function(crs) !is.null(crs) && !is.na(crs), candidates)
  if (!length(valid)) {
    # lidR does not decode geocentric GeoKeys for LAS 1.4. The geographic
    # key can also describe the base datum of a user-defined projection.
    tags <- c(header@EVLR[["GeoKeyDirectoryTag"]]$tags, header@VLR[["GeoKeyDirectoryTag"]]$tags)
    inline_values <- function(key) {
      matching <- Filter(function(tag) tag$key == key && tag[["tiff tag location"]] == 0L &&
                           tag$count == 1L, tags)
      values <- unique(vapply(matching, `[[`, integer(1), "value offset"))
      if (length(values) > 1L) abort("Point cloud header contains conflicting CRS GeoKeys")
      values
    }
    model <- inline_values(1024L)
    geographic_or_geocentric <- isTRUE(model %in% c(2L, 3L))
    if (!length(model) || isTRUE(model == 1L) || geographic_or_geocentric) {
      epsg <- inline_values(if (geographic_or_geocentric) 2048L else 3072L)
      crs <- if (isTRUE(epsg %in% 1024:32766)) {
        tryCatch(sf::st_crs(epsg), error = function(error) sf::NA_crs_)
      } else sf::NA_crs_
      if (!is.na(crs)) return(crs)
      if (isTRUE(model == 1L) || isTRUE(epsg == 32767L)) {
        abort("Point cloud header declares a CRS without a supported projected EPSG code or WKT")
      }
    }
    return(sf::NA_crs_)
  }
  if (any(vapply(valid[-1L], function(crs) crs != valid[[1L]], logical(1)))) {
    abort("Point cloud header contains conflicting valid CRS records")
  }
  valid[[1L]]
}

same_horizontal_crs <- function(source_crs, target_crs, bounds, tolerance_m = 0.001) {
  if (is.na(source_crs) || is.na(target_crs) ||
      isTRUE(sf::st_is_longlat(source_crs)) || isTRUE(sf::st_is_longlat(target_crs))) return(FALSE)
  if (source_crs == target_crs) return(TRUE)
  xy <- rbind(
    c(bounds$xmin, bounds$ymin), c(bounds$xmax, bounds$ymax),
    c((bounds$xmin + bounds$xmax) / 2, (bounds$ymin + bounds$ymax) / 2)
  )
  points <- sf::st_sfc(lapply(seq_len(nrow(xy)), function(index) sf::st_point(xy[index, ])),
                       crs = source_crs)
  transformed <- tryCatch(
    sf::st_coordinates(suppressWarnings(sf::st_transform(points, target_crs)))[, 1:2, drop = FALSE],
    error = function(error) NULL
  )
  !is.null(transformed) && all(is.finite(transformed)) &&
    max(abs(transformed - xy)) <= tolerance_m
}

is_geocentric_wkt <- function(wkt) {
  source <- sub("^BOUNDCRS\\[\\s*SOURCECRS\\[\\s*", "", wkt)
  if (grepl("^GEOCCS\\[", source)) return(TRUE)
  if (!grepl("^(GEODCRS|GEODETICCRS)\\[", source)) return(FALSE)
  # Inspect the source coordinate system, not the BOUNDCRS target.
  source <- sub("(?s)\\]\\s*,\\s*TARGETCRS\\[.*$", "", source, perl = TRUE)
  grepl("CS\\[\\s*Cartesian\\s*,\\s*3\\s*\\]", source)
}

# Reduce a non-geocentric 3D Cartesian CRS to its horizontal 2D version.
# GeoTIFF keys hold only horizontal CRSs, and GDAL would otherwise
# write the CRS to a .aux.xml side file and a wrong one into the GeoTIFF.
horizontal_wkt <- function(wkt) {
  if (is_geocentric_wkt(wkt) || !grepl("CS\\[Cartesian,\\s*3\\]", wkt)) return(wkt)
  chars <- strsplit(wkt, "", fixed = TRUE)[[1L]]
  for (start in rev(as.integer(gregexpr("AXIS[", wkt, fixed = TRUE)[[1L]]))) {
    depth <- 0L
    for (end in (start + 4L):length(chars)) {
      depth <- depth + (chars[[end]] == "[") - (chars[[end]] == "]")
      if (depth == 0L) break
    }
    axis <- substr(wkt, start, end)
    if (grepl("ORDER[3]", axis, fixed = TRUE)) {
      wkt <- paste0(sub(",\\s*$", "", substr(wkt, 1L, start - 1L)), substr(wkt, end + 1L, nchar(wkt)))
      break
    }
  }
  sub("CS\\[Cartesian,\\s*3\\]", "CS[Cartesian,2]", wkt)
}

# LAS WKT and GeoTIFF may carry WGS 84 geocentric without the top-level EPSG ID.
is_inventory_standin <- function(crs) {
  isTRUE(crs$epsg == 4978L) ||
    (!is.na(crs) && identical(crs$proj4string, sf::st_crs(4978)$proj4string))
}

local_inventory_crs <- function(crs) is.na(crs) || is_inventory_standin(crs)

same_local_inventory_crs <- function(source_crs, raster_crs) {
  (is.na(source_crs) && is.na(raster_crs)) ||
    (is_inventory_standin(source_crs) && is_inventory_standin(raster_crs))
}

near_geocentric_origin <- function(bounds) {
  xyz <- unlist(bounds[c("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")], use.names = FALSE)
  if (length(xyz) != 6L || any(!is.finite(xyz))) return(FALSE)
  farthest <- apply(matrix(abs(xyz), nrow = 2L), 2L, max)
  sum(farthest^2) < 6000000^2
}

validate_inventory_crs <- function(crs, bounds) {
  if (is.na(crs)) {
    xy_spans <- c(bounds$xmax - bounds$xmin, bounds$ymax - bounds$ymin)
    if (max(xy_spans) < 1) {
      abort("Point cloud has no CRS and spans less than one unit in both X and Y; supply a verified projected metre CRS")
    }
    if (max(abs(c(bounds$zmin, bounds$zmax))) > 10000 || bounds$zmax - bounds$zmin > 10000) {
      abort("Point cloud has no CRS and elevations or elevation range exceed 10,000 units; supply a verified projected metre CRS")
    }
    centre <- c(mean(c(bounds$xmin, bounds$xmax)), mean(c(bounds$ymin, bounds$ymax)),
                mean(c(bounds$zmin, bounds$zmax)))
    radius <- sqrt(sum(centre^2))
    # A UTM northing can sit inside the ECEF radius band. The elevation
    # check above catches ECEF away from the equator. Near the equator,
    # prefer a plausible UTM frame when the coordinates are ambiguous.
    utm_like <- centre[[1L]] >= 0 && centre[[1L]] <= 1000000 && centre[[2L]] >= 0
    if (!utm_like && radius >= 6350000 && radius <= 6400000) {
      abort("Point cloud has no CRS and its coordinates resemble geocentric (ECEF) coordinates; supply a verified projected metre CRS")
    }
    return(invisible(crs))
  }
  if (is_inventory_standin(crs) && near_geocentric_origin(bounds)) return(invisible(crs))
  if (is_inventory_standin(crs) || is_geocentric_wkt(crs$wkt)) {
    abort("Point cloud has a geocentric CRS; only local EPSG:4978 stand-ins are supported")
  }
  if (isTRUE(sf::st_is_longlat(crs)) ||
      !tolower(crs$units_gdal %||% "") %in% c("metre", "meter", "metres", "meters")) {
    abort("Point cloud CRS must be projected with metre units")
  }
  invisible(crs)
}

inventory_crs_label <- function(crs) {
  if (is.na(crs)) return("local (assumed metres)")
  if (is_inventory_standin(crs)) return("local (EPSG:4978 stand-in)")
  if (is.na(crs$epsg)) crs$wkt else sprintf("EPSG:%d", crs$epsg)
}

with_geographic_coordinates <- function(inventory, crs) {
  result <- data.table::copy(inventory)
  if (!all(c("x", "y", "z") %in% names(result))) abort("Inventory lacks source x, y, or z coordinates")
  if (any(!is.finite(result$x) | !is.finite(result$y) | !is.finite(result$z))) {
    abort("Inventory contains non-finite source coordinates")
  }
  if (local_inventory_crs(crs)) {
    result[, `:=`(longitude = NA_real_, latitude = NA_real_)]
    return(result)
  }
  geo <- sf::st_as_sf(as.data.frame(result), coords = c("x", "y"), crs = crs)
  transformed <- sf::st_transform(geo, 4326)
  coordinates <- sf::st_coordinates(transformed)
  result[, `:=`(longitude = coordinates[, 1L], latitude = coordinates[, 2L])]
  if (any(!is.finite(result$longitude) | !is.finite(result$latitude) |
          abs(result$longitude) > 180 | abs(result$latitude) > 90)) {
    abort("Inventory WGS84 coordinate transformation produced invalid positions")
  }
  result
}

# Declared vertical axis of a CRS: its datum name and metres per unit, or NULL
# parts when nothing vertical is declared. A separate vertical CRS (compound
# CRS) names both; a 3D projected or geographic CRS has an "up" axis whose
# unit follows it or closes its coordinate system.
vertical_reference <- function(crs) {
  wkt <- if (inherits(crs, "crs") && !is.na(crs)) crs$wkt else ""
  unit_after <- function(text) {
    unit <- regmatches(text, regexec("(LENGTHUNIT|UNIT)\\[\"[^\"]+\",\\s*([0-9.eE+-]+)", text))[[1L]]
    if (length(unit)) as.numeric(unit[[3L]]) else NULL
  }
  start <- regexpr("VERTCRS\\[|VERT_CS\\[", wkt)
  if (start >= 0L) {
    vertical <- substring(wkt, start)
    datum <- regmatches(vertical, regexec("(VDATUM|VERTICALDATUM|VERT_DATUM)\\[\"([^\"]+)\"", vertical))[[1L]]
    return(list(datum = if (length(datum)) datum[[3L]] else NULL, metres_per_unit = unit_after(vertical)))
  }
  up <- regexpr("AXIS\\[\"[^\"]*\",\\s*up", wkt, ignore.case = TRUE)
  if (up < 0L) return(list(datum = NULL, metres_per_unit = NULL))
  list(datum = NULL, metres_per_unit = unit_after(substring(wkt, up)))
}

# Heights are point Z minus DTM value, both taken as metres. A declared
# non-metre vertical unit on either side, or two different declared vertical
# datums, would give wrong heights, so they are refused. Undeclared vertical
# metadata keeps the documented metre assumption.
validate_vertical_compatibility <- function(source_crs, raster_crs = sf::NA_crs_, band_unit = "") {
  cloud <- vertical_reference(source_crs)
  terrain <- vertical_reference(raster_crs)
  for (side in list(list(name = "point cloud", reference = cloud), list(name = "DTM", reference = terrain))) {
    factor <- side$reference$metres_per_unit
    if (!is.null(factor) && is.finite(factor) && abs(factor - 1) > 1e-9) {
      abort(sprintf("The %s declares vertical units of %g m; heights need metres", side$name, factor))
    }
  }
  band_unit <- trimws(band_unit)
  if (nzchar(band_unit) && !tolower(band_unit) %in% c("m", "metre", "meter", "metres", "meters")) {
    abort(sprintf("The DTM band declares unit '%s'; heights need metres", band_unit))
  }
  if (!is.null(cloud$datum) && !is.null(terrain$datum) && !identical(cloud$datum, terrain$datum)) {
    abort(sprintf("Point cloud vertical datum %s and DTM vertical datum %s differ", cloud$datum, terrain$datum))
  }
  invisible(TRUE)
}
