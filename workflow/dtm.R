# Terrain model: a supplied DTM checked against the cloud, or one generated in
# tiles (directly or from streamed ground candidates), written as GeoTIFF.

has_valid_ground <- function(las) {
  if (!"Classification" %in% names(las@data)) return(FALSE)
  ground <- las@data[Classification == 2 & is.finite(X) & is.finite(Y)]
  nrow(ground) >= 3L && length(unique(ground$X)) >= 2L && length(unique(ground$Y)) >= 2L
}

make_dtm <- function(las, resolution) {
  if (has_valid_ground(las)) {
    grounded <- las
    method <- "classification_2"
  } else {
    grounded <- lidR::classify_ground(las, lidR::csf(), last_returns = FALSE)
    if (!has_valid_ground(grounded)) abort("Ground classification did not produce enough ground points for a DTM")
    method <- "csf"
  }
  dtm <- lidR::rasterize_terrain(grounded, res = resolution, algorithm = lidR::tin())
  if (is.null(dtm) || all(is.na(terra::values(dtm)))) abort("DTM generation produced no valid cells")
  list(las = grounded, dtm = dtm, method = method)
}

warn_unused_dtm_crs_override <- function(config, crs) {
  if (isTRUE(config$dtm_crs_local_ok) && !local_inventory_crs(crs)) {
    message("WARNING: --dtm-crs-local-ok has no effect for a projected point cloud")
  }
}

load_supplied_dtm <- function(path, source_crs, bounds, stage_dir, dtm_crs_local_ok = FALSE) {
  if (!file.exists(path) || dir.exists(path)) abort(sprintf("DTM does not exist: %s", path))
  dtm <- terra::rast(path, guessCRS = FALSE)
  if (terra::nlyr(dtm) != 1L) abort("Supplied DTM must have exactly one raster band")
  raster_wkt <- terra::crs(dtm)
  raster_crs <- sf::st_crs(if (nzchar(raster_wkt)) raster_wkt else NA_character_)
  local <- local_inventory_crs(source_crs)
  dropped_crs_wkt <- NULL
  matching <- if (local) {
    projected_metres <- !is.na(raster_crs) &&
      grepl("^(BOUNDCRS\\[\\s*SOURCECRS\\[\\s*)?(PROJCRS|PROJCS|DERIVEDPROJCRS)\\[", raster_crs$wkt) &&
      tolower(raster_crs$units_gdal %||% "") %in% c("metre", "meter", "metres", "meters")
    if (projected_metres) {
      if (!isTRUE(dtm_crs_local_ok)) {
        abort(paste("A local point cloud requires a DTM without a CRS or with the local EPSG:4978 stand-in.",
                    "Use --dtm-crs-local-ok true only if the projected DTM is already in the cloud's metre coordinates."))
      }
      dropped_crs_wkt <- raster_wkt
    }
    is.na(raster_crs) || (is_inventory_standin(raster_crs) && near_geocentric_origin(bounds)) ||
      projected_metres
  } else same_horizontal_crs(source_crs, raster_crs, bounds)
  if (!matching) {
    abort("Supplied DTM and point cloud must have the same valid CRS or equivalent horizontal CRS")
  }
  validate_vertical_compatibility(source_crs, raster_crs, terra::units(dtm) %||% "")
  if (terra::xmin(dtm) > bounds$xmin || terra::xmax(dtm) < bounds$xmax ||
      terra::ymin(dtm) > bounds$ymin || terra::ymax(dtm) < bounds$ymax) {
    abort("Supplied DTM must cover the full point-cloud extent")
  }
  output <- file.path(stage_dir, "dtm_full.tif")
  if (local && !same_local_inventory_crs(source_crs, raster_crs)) {
    # The full extent check above compares native XY values. Preserve those
    # values while carrying the cloud's local frame into the output.
    terra::crs(dtm) <- source_crs$wkt %||% ""
    write_geotiff(dtm, output)
  } else if (!file.copy(path, output, overwrite = TRUE)) {
    abort("Could not stage the supplied DTM")
  }
  if (!is.null(dropped_crs_wkt)) {
    message("WARNING: --dtm-crs-local-ok dropped the projected DTM CRS and used the cloud's local frame")
  }
  list(
    las = NULL, dtm = terra::rast(output, guessCRS = FALSE), method = "supplied", strategy = "supplied",
    workers = 0L, valid_chunk_count = 0L, candidate_metadata = NULL, dropped_crs_wkt = dropped_crs_wkt,
    worker_peak_rss_sum_kb = 0, worker_peak_rss_max_kb = 0
  )
}

record_inventory_terrain_fills <- function(result, distances) {
  result$filled_cells <- length(distances)
  result$max_fill_distance_m <- max(c(0, distances))
  if (result$filled_cells > 0L) {
    message(sprintf("WARNING: DTM height lookup used %d filled NoData cells (largest fill distance: %.6g m)",
                    result$filled_cells, result$max_fill_distance_m))
  }
  result
}

inventory_terrain_metadata <- function(config, result) {
  fields <- list(terrain_lookup = config$dtm_lookup,
                 fill_cap_m = terrain_fill_cap(config),
                 filled_cells = result$filled_cells %||% 0L,
                 max_fill_distance_m = result$max_fill_distance_m %||% 0)
  if (!is.null(result$dropped_crs_wkt)) fields$dropped_crs_wkt <- result$dropped_crs_wkt
  fields
}

# DEFLATE without predictor: lossless and readable by every TIFF reader.
write_geotiff <- function(raster, path, ...) {
  terra::crs(raster) <- horizontal_wkt(terra::crs(raster))
  terra::writeRaster(raster, path, overwrite = TRUE, gdal = "COMPRESS=DEFLATE", ...)
}

spatial_chunks <- function(bounds, size) {
  x_breaks <- seq(floor(bounds$xmin / size) * size, ceiling(bounds$xmax / size) * size, by = size)
  y_breaks <- seq(floor(bounds$ymin / size) * size, ceiling(bounds$ymax / size) * size, by = size)
  if (length(x_breaks) < 2L) x_breaks <- c(x_breaks, x_breaks + size)
  if (length(y_breaks) < 2L) y_breaks <- c(y_breaks, y_breaks + size)
  # Core reads are half-open on their upper edges to avoid double counting.
  # Add a final interval when the point-cloud maximum lies exactly on a grid
  # line so points on that maximum are still assigned to one chunk.
  if (tail(x_breaks, 1L) <= bounds$xmax) x_breaks <- c(x_breaks, tail(x_breaks, 1L) + size)
  if (tail(y_breaks, 1L) <= bounds$ymax) y_breaks <- c(y_breaks, tail(y_breaks, 1L) + size)
  grid <- expand.grid(x = seq_len(length(x_breaks) - 1L), y = seq_len(length(y_breaks) - 1L))
  lapply(seq_len(nrow(grid)), function(index) {
    x <- grid$x[[index]]
    y <- grid$y[[index]]
    c(xmin = x_breaks[[x]], xmax = x_breaks[[x + 1L]], ymin = y_breaks[[y]], ymax = y_breaks[[y + 1L]])
  })
}

read_spatial_chunk <- function(input, extent, crs = NULL) {
  filter <- sprintf(
    "-keep_xy %.10f %.10f %.10f %.10f",
    extent[["xmin"]], extent[["ymin"]], extent[["xmax"]], extent[["ymax"]]
  )
  cloud <- suppressWarnings(lidR::readLAS(input, select = "c", filter = filter))
  if (is.null(cloud) || lidR::is.empty(cloud)) return(NULL)
  if (!is.null(crs) && is.na(suppressWarnings(sf::st_crs(cloud)))) sf::st_crs(cloud) <- crs
  cloud
}

parallel_chunk_map <- function(values, workers, fun) {
  workers <- min(as.integer(workers), length(values))
  if (workers <= 1L) return(lapply(values, fun))
  results <- parallel::mclapply(
    values,
    fun,
    mc.cores = workers,
    mc.preschedule = TRUE,
    mc.set.seed = FALSE
  )
  failed <- vapply(results, function(result) is.null(result) || inherits(result, "try-error"), logical(1))
  if (any(failed)) {
    first <- results[[which(failed)[[1L]]]]
    abort(sprintf("Parallel DTM worker failed: %s",
                  if (is.null(first)) "worker exited without a result" else as.character(first)))
  }
  results
}

chunked_dtm <- function(input, chunks, buffer, resolution, work_dir, stage_dir, workers = 1L, crs = NULL) {
  partial_dir <- file.path(work_dir, "dtm")
  dir.create(partial_dir, recursive = TRUE)
  bounds <- point_cloud_bounds(input)
  # Every scheduled tile answers: a path, or an explicit empty record. A NULL
  # can then only be a worker that died, which parallel_chunk_map refuses.
  empty_tile <- list(path = NA_character_)
  process_chunk <- function(index) {
    lidR::set_lidr_threads(1L)
    core <- chunks[[index]]
    buffered <- core + c(xmin = -buffer, xmax = buffer, ymin = -buffer, ymax = buffer)
    las <- read_spatial_chunk(input, buffered, crs = bounds$crs)
    if (is.null(las)) return(empty_tile)
    if (nrow(las@data) < 3L || length(unique(las@data$X)) < 2L || length(unique(las@data$Y)) < 2L) {
      return(empty_tile)
    }
    result <- make_dtm(las, resolution)
    # Points only in the buffer give a raster beside the core; crop would fail.
    grid <- terra::ext(result$dtm)
    if (grid$xmax <= core[["xmin"]] || grid$xmin >= core[["xmax"]] ||
        grid$ymax <= core[["ymin"]] || grid$ymin >= core[["ymax"]]) return(empty_tile)
    tile <- terra::crop(
      result$dtm,
      terra::ext(core[["xmin"]], core[["xmax"]], core[["ymin"]], core[["ymax"]])
    )
    if (terra::ncell(tile) == 0L || all(is.na(terra::values(tile)))) return(empty_tile)
    path <- file.path(partial_dir, sprintf("dtm_%05d.tif", index))
    terra::writeRaster(tile, path, overwrite = TRUE)
    list(path = path, method = result$method, peak_rss_kb = process_peak_rss_kb())
  }
  results <- parallel_chunk_map(as.list(seq_along(chunks)), workers, process_chunk)
  results <- Filter(function(result) !is.na(result$path), results)
  partials <- vapply(results, `[[`, character(1), "path")
  methods <- vapply(results, `[[`, character(1), "method")
  if (!length(partials)) abort("Chunked DTM generation produced no valid cells")
  dtm <- terra::vrt(partials)
  target <- terra::ext(
    floor(bounds$xmin / resolution) * resolution,
    ceiling(bounds$xmax / resolution) * resolution,
    floor(bounds$ymin / resolution) * resolution,
    ceiling(bounds$ymax / resolution) * resolution
  )
  dtm <- terra::extend(dtm, target)
  # The DTM is in the point cloud's CRS, also when the ground candidates (or
  # lidR) could not carry it, as for a 3D projected WKT.
  if (!is.null(crs)) terra::crs(dtm) <- crs$wkt %||% ""
  names(dtm) <- "dtm"
  output <- file.path(stage_dir, "dtm_full.tif")
  write_geotiff(dtm, output)
  list(
    dtm = terra::rast(output, guessCRS = FALSE),
    method = if (all(methods == "classification_2")) "chunked_classification_2" else "chunked_csf",
    chunk_count = length(chunks),
    valid_chunk_count = length(partials),
    workers = min(as.integer(workers), length(chunks)),
    worker_peak_rss_sum_kb = sum(vapply(results, `[[`, numeric(1), "peak_rss_kb")),
    worker_peak_rss_max_kb = max(vapply(results, `[[`, numeric(1), "peak_rss_kb"))
  )
}

header_point_count <- function(header) {
  value <- header@PHB[["Number of point records"]]
  if (is.null(value)) abort("LAS header does not declare a point count")
  as.numeric(value)
}

streaming_dtm_candidates <- function(input, config, work_dir) {
  candidate_dir <- file.path(work_dir, "dtm_candidates")
  root <- if (exists("repository_root", inherits = TRUE)) {
    get("repository_root", inherits = TRUE)
  } else {
    normalizePath(getwd(), mustWork = TRUE)
  }
  script <- file.path(root, "workflow", "stream_dtm_candidates.py")
  if (!file.exists(script)) abort(sprintf("Streaming DTM helper is missing: %s", script))
  log_path <- file.path(work_dir, "dtm_candidates.log")
  arguments <- c(
    "--input", input,
    "--output-dir", candidate_dir,
    "--candidate-resolution", as.character(config$dtm_candidate_resolution),
    "--output-resolution", as.character(config$dtm_resolution),
    "--workers", as.character(config$dtm_workers),
    "--memory-bytes", format(memory_budget_bytes(), scientific = FALSE)
  )
  status <- system2("python3", shQuote(c(script, arguments)), stdout = log_path, stderr = log_path)
  if (!identical(status, 0L)) {
    detail <- if (file.exists(log_path)) paste(tail(readLines(log_path, warn = FALSE), 20L), collapse = "\n") else ""
    abort(sprintf("Streaming DTM candidate generation failed%s", if (nzchar(detail)) paste0(":\n", detail) else ""))
  }
  metadata_path <- file.path(candidate_dir, "candidate_metadata.json")
  candidate_path <- file.path(candidate_dir, "minimum_candidates.laz")
  if (!file.exists(metadata_path) || !file.exists(candidate_path)) {
    abort("Streaming DTM candidate generation did not produce its declared outputs")
  }
  list(
    path = candidate_path,
    metadata = jsonlite::fromJSON(metadata_path, simplifyVector = TRUE)
  )
}

make_inventory_dtm <- function(input, bounds, config, work_dir, stage_dir) {
  if (!is.null(config$dtm)) {
    return(load_supplied_dtm(config$dtm, bounds$crs, bounds, stage_dir, config$dtm_crs_local_ok))
  }
  input_points <- if (!is.null(bounds$point_count)) bounds$point_count else
    sum(vapply(bounds$headers, header_point_count, numeric(1)))
  strategy <- config$dtm_strategy
  if (identical(strategy, "auto")) {
    strategy <- if (input_points >= config$dtm_streaming_threshold) "streaming" else "spatial"
  }
  if (identical(strategy, "spatial")) {
    result <- chunked_dtm(
      input, spatial_chunks(bounds, config$read_chunk_size), config$chunk_buffer, config$dtm_resolution,
      work_dir, stage_dir, config$dtm_workers, bounds$crs
    )
    result$strategy <- "spatial"
    result$candidate_metadata <- NULL
    return(result)
  }

  candidates <- streaming_dtm_candidates(input, config, work_dir)
  candidate_bounds <- point_cloud_bounds(candidates$path)
  candidate_chunks <- spatial_chunks(candidate_bounds, config$read_chunk_size)
  result <- chunked_dtm(
    candidates$path, candidate_chunks, config$chunk_buffer,
    config$dtm_resolution, work_dir, stage_dir, config$dtm_workers, bounds$crs
  )
  result$method <- paste0("streaming_candidates_", result$method)
  result$strategy <- "streaming"
  result$candidate_metadata <- candidates$metadata
  result
}

# One DTM from the whole in-memory cloud (the CSP path), written and read back
# so heights come from the same Float32 GeoTIFF as in the tiled readers.
in_memory_dtm <- function(las, crs, resolution, stage_dir) {
  generated <- make_dtm(las, resolution)
  if (local_inventory_crs(crs)) terra::crs(generated$dtm) <- crs$wkt %||% ""
  names(generated$dtm) <- "dtm"
  write_geotiff(generated$dtm, file.path(stage_dir, "dtm_full.tif"))
  generated$dtm <- terra::rast(file.path(stage_dir, "dtm_full.tif"), guessCRS = FALSE)
  generated
}
