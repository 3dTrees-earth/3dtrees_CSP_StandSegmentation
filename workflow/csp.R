# Comparative shortest path (CSP) segmentation: seeds, routing and the
# segmented cloud.

read_supplied_seeds <- function(path) {
  if (!file.exists(path)) abort(sprintf("Seed file does not exist: %s", path))
  seeds <- data.table::fread(path)
  required <- c("X", "Y", "Z", "TreeID")
  missing <- setdiff(required, names(seeds))
  if (length(missing)) abort(sprintf("Seed file is missing columns: %s", paste(missing, collapse = ", ")))
  seeds <- as.data.frame(seeds[, ..required])
  if (!nrow(seeds) || anyNA(seeds) || !all(vapply(seeds, is.numeric, logical(1))) ||
      any(!is.finite(as.matrix(seeds)))) {
    abort("Seed columns must contain finite, non-missing numeric values")
  }
  if (any(seeds$TreeID <= 0) || any(seeds$TreeID != as.integer(seeds$TreeID)) || anyDuplicated(seeds$TreeID)) {
    abort("Seed TreeID values must be unique positive integers")
  }
  seeds
}

# Each CSP tree carries the seed it grew from: TreeID is its instance ID, and
# seed Z is a height above the terrain like the routed cloud.
add_seed_columns <- function(inventory, seeds) {
  row <- match(as.numeric(inventory$instance_id), seeds$TreeID)
  inventory[, `:=`(seed_x = seeds$X[row], seed_y = seeds$Y[row], seed_height_m = seeds$Z[row])]
}

run_csp <- function(las, config, stage_dir) {
  seeds <- if (config$seed_mode == "supplied") {
    read_supplied_seeds(config$seed_file)
  } else {
    CspStandSegmentation::find_base_coordinates_raster(
      las,
      res = config$seed_resolution,
      zmin = config$seed_z_min,
      zmax = config$seed_z_max,
      q = config$seed_quantile,
      eps = config$seed_eps
    )
  }
  if (!nrow(seeds)) abort("CSP seed detection produced no seeds")
  if (nrow(seeds) < 2L) abort("CSP requires at least two effective seeds with upstream version 0.2.0")
  if (isTRUE(config$debug_outputs)) {
    data.table::fwrite(seeds, file.path(stage_dir, "effective_seeds.tsv"), sep = "\t", na = "")
  }

  weighted <- any(c(config$verticality_weight, config$linearity_weight, config$sphericity_weight) > 0)
  working <- las
  if (weighted) {
    working <- CspStandSegmentation::add_geometry(
      working,
      k = config$geometry_k,
      n_cores = config$geometry_threads
    )
  }
  working <- lidR::add_lasattribute(working, seq_len(nrow(working@data)), "CSPPointIndex", "Temporary point index")
  segmented <- CspStandSegmentation::csp_cost_segmentation(
    working,
    seeds,
    Voxel_size = config$voxel_resolution,
    V_w = config$verticality_weight,
    L_w = config$linearity_weight,
    S_w = config$sphericity_weight,
    N_cores = config$routing_workers,
    N_trees = 1
  )
  if (!all(c("TreeID", "CSPPointIndex") %in% names(segmented@data))) abort("CSP did not return point assignments")
  point_indices <- as.integer(round(segmented@data$CSPPointIndex))
  valid <- !is.na(point_indices) & point_indices >= 1L & point_indices <= nrow(las@data)
  if (!any(valid)) abort("CSP returned no assignments that could be mapped to input points")
  ids <- integer(nrow(las@data))
  ids[point_indices[valid]] <- as.integer(segmented@data$TreeID[valid])
  list(
    seeds = seeds,
    ids = ids,
    assigned_point_count = sum(ids > 0L),
    unassigned_point_count = sum(ids == 0L)
  )
}

# The CSP cloud is the whole input, every dimension kept, plus PredInstance_CSP.
write_csp_cloud <- function(input, crs, csp_ids, path) {
  output <- suppressWarnings(lidR::readLAS(input))
  if ("PredInstance_CSP" %in% names(output@data)) abort("Input already contains PredInstance_CSP")
  if (nrow(output@data) != length(csp_ids)) abort("CSP IDs do not match the input points")
  if (is.na(sf::st_crs(output))) sf::st_crs(output) <- crs
  output <- lidR::add_lasattribute(output, csp_ids, "PredInstance_CSP", "CSP tree instance ID")
  lidR::writeLAS(output, path)
  invisible(path)
}

# CSP needs the whole cloud in memory: read it, build or load the DTM,
# segment, then inventory every requested segmentation plus PredInstance_CSP.
run_csp_inventory <- function(config, input, stage_dir, output_parent, started) {
  bounds <- point_cloud_bounds(input)
  crs <- bounds$crs
  validate_inventory_crs(crs, bounds)
  validate_vertical_compatibility(crs)
  warn_unused_dtm_crs_override(config, crs)
  read_specs <- c(config$segmentation_specs, list(list(attributes = unique(c(
    config$inventory_attributes, if (is.null(config$dtm)) "Classification"
  )))))
  las <- read_point_cloud(input, read_specs)
  if (is.na(sf::st_crs(las))) sf::st_crs(las) <- crs
  read_metadata <- list(input_points = nrow(las@data), input_dimensions = names(las@data),
                        input_read_selectors = unname(attr(las, "read_selectors")),
                        input_dimensions_dropped = unname(attr(las, "dropped_dimensions")))
  validate_specs(las, config$segmentation_specs)
  area <- determine_area(las)
  dtm_result <- if (is.null(config$dtm)) {
    in_memory_dtm(las, crs, config$dtm_resolution, stage_dir)
  } else {
    load_supplied_dtm(config$dtm, crs, list(
      xmin = min(las@data$X), xmax = max(las@data$X), ymin = min(las@data$Y), ymax = max(las@data$Y),
      zmin = bounds$zmin, zmax = bounds$zmax
    ), stage_dir, config$dtm_crs_local_ok)
  }
  if (!is.null(dtm_result$las)) las <- dtm_result$las
  fill <- new_terrain_fill(dtm_result$dtm, config)
  las@data <- normalize_inventory_points(las@data, dtm_result$dtm, config$dtm_lookup, fill)
  las <- lidR::las_update(las)

  csp <- run_csp(las, config, stage_dir)
  write_csp_cloud(input, crs, csp$ids, file.path(stage_dir, "segmented_csp.laz"))
  las <- lidR::add_lasattribute(las, csp$ids, "PredInstance_CSP", "CSP tree instance ID")
  config$segmentation_specs <- c(config$segmentation_specs,
                                 list(list(instance = "PredInstance_CSP", source = "CSP", non_tree_ids = 0)))
  validate_specs(las, config$segmentation_specs)
  inventories <- lapply(config$segmentation_specs, function(spec) {
    inventory_from_points(las@data, spec, config, dtm_result$dtm, fill)
  })
  names(inventories) <- names(inventory_layouts(config$segmentation_specs))
  inventories[["CSP"]] <- add_seed_columns(inventories[["CSP"]], csp$seeds)
  dtm_result <- record_inventory_terrain_fills(dtm_result, terrain_fill_distances(fill))
  finish_run(config, input, stage_dir, started, inventories, area, crs, dtm_result,
             c(read_metadata, list(csp_enabled = TRUE, csp_seed_count = nrow(csp$seeds),
                                   csp_unassigned_point_count = csp$unassigned_point_count)),
             read_metadata$input_points)
}
