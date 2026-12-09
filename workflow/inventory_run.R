# Inventory without CSP: header, DTM, one streaming reader, then the shared
# finish. Memory is bounded by the reader, not by the cloud.
run_chunked_inventory <- function(config, input, stage_dir, output_parent, started) {
  work_dir <- tempfile("csp-chunks-", tmpdir = scratch_parent(config, output_parent))
  dir.create(work_dir)
  on.exit(unlink(work_dir, recursive = TRUE, force = TRUE), add = TRUE)
  bounds <- point_cloud_bounds_python(input, work_dir)
  crs <- bounds$crs
  validate_inventory_crs(crs, bounds)
  validate_vertical_compatibility(crs)
  warn_unused_dtm_crs_override(config, crs)
  available <- c("X", "Y", "Z", inventory_canonical_names(bounds$available_dimensions))
  for (spec in config$segmentation_specs) {
    missing <- setdiff(inventory_spec_dimensions(spec), available)
    if (length(missing)) abort(sprintf("Requested dimensions are missing for %s: %s", spec$instance, paste(missing, collapse = ", ")))
  }

  message("CSP workflow: preparing DTM")
  dtm_started <- Sys.time()
  dtm_result <- make_inventory_dtm(input, bounds, config, work_dir, stage_dir)
  dtm_elapsed_seconds <- as.numeric(difftime(Sys.time(), dtm_started, units = "secs"))
  message(sprintf("CSP workflow: DTM ready in %.1f s; preparing inventory reader", dtm_elapsed_seconds))
  prepared <- prepare_inventory_reader(input, config, work_dir, stage_dir)
  area <- list(area_m2 = polygon_area(prepared$hull$x, prepared$hull$y), area_source = "point_cloud_convex_hull")

  inventory_started <- Sys.time()
  measured <- prepared$measure(dtm_result$dtm)
  inventories <- measured$inventories
  dtm_result <- record_inventory_terrain_fills(dtm_result, attr(inventories, "terrain_fills"))
  inventory_elapsed_seconds <- as.numeric(difftime(Sys.time(), inventory_started, units = "secs"))
  message(sprintf("CSP workflow: inventory ready in %.1f s; exporting", inventory_elapsed_seconds))

  candidates <- dtm_result$candidate_metadata
  candidate_fields <- c("candidate_resolution_m", "candidate_xy_mode", "candidate_points", "elapsed_seconds",
                        "average_cpu_cores", "worker_peak_rss_sum_upper_bound_kb", "parent_peak_rss_kb")
  candidate_metadata <- if (is.null(candidates)) list() else stats::setNames(
    candidates[candidate_fields], paste0("dtm_", sub("^(candidate_)?", "candidate_", candidate_fields)))
  metadata <- c(list(
    csp_enabled = FALSE, csp_seed_count = 0L, csp_unassigned_point_count = 0L,
    dtm_elapsed_seconds = dtm_elapsed_seconds,
    inventory_elapsed_seconds = inventory_elapsed_seconds,
    dtm_workers = dtm_result$workers,
    dtm_valid_chunk_count = dtm_result$valid_chunk_count,
    dtm_strategy = dtm_result$strategy,
    dtm_worker_peak_rss_sum_kb = dtm_result$worker_peak_rss_sum_kb,
    dtm_worker_peak_rss_max_kb = dtm_result$worker_peak_rss_max_kb,
    inventory_workers = config$inventory_workers
  ), candidate_metadata, prepared$metadata, measured$metadata)
  finish_run(config, input, stage_dir, started, inventories, area, crs, dtm_result, metadata, prepared$point_count)
}
